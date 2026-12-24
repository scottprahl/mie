"""Update or check the citation in CITATION.cff and README.rst.

Run this before tagging a release (``make citation``), after setting VERSION in
the Makefile, so the tagged commit carries the right citation.

Update mode (default) writes the version and date to CITATION.cff and README.rst,
the date to VERSION_DATE in the Makefile, and replaces "(unreleased)" in the top
entry of CHANGELOG.rst with the date.

Check mode (``--check``) changes nothing.  It exits with status 1 if any of these
do not have the version in the Makefile, if the top changelog entry has no date,
or, with ``--tag``, if the release tag differs.

This is the script used by the Python packages, changed to read the Makefile.
"""

from __future__ import annotations

import argparse
import datetime
import re
import sys
from pathlib import Path

import yaml

MAKEFILE = Path("Makefile")
CITATION = Path("CITATION.cff")
README = Path("README.rst")
CHANGELOG = Path("CHANGELOG.rst")

# a release heading such as "0.6.1 (2026-01-05)" or "0.7.0 (unreleased)", underlined with dashes
CHANGELOG_HEADING = re.compile(r"^(\d+\.\d+\.\d+\S*) \(([^)]*)\)\n-+$", re.MULTILINE)

PROSE_YEAR = re.compile(r"(Prahl,\s*S\.\s*\()(\d{4})(\)\.)")
PROSE_VERSION = re.compile(r"\(Version ([^)]+)\)")
# only the software entry: a paper that is also cited keeps its own year
BIBTEX_SOFTWARE = re.compile(r"@software\{.*?^\s*\}", re.DOTALL | re.MULTILINE)
BIBTEX_KEY_YEAR = re.compile(r"(@software\{\w*?)(\d{4})(\s*,)")  # e.g. @software{package_prahl_2026,
BIBTEX_YEAR = re.compile(r"(year\s*=\s*\{)(\d{4})(\s*\},)")
BIBTEX_VERSION = re.compile(r"(version\s*=\s*\{)([^}]+?)(\s*\},)")


def make_variable(name: str) -> str:
    """Return the value of a variable in the Makefile."""
    m = re.search(rf"^{name}\s*=\s*(\S+)", MAKEFILE.read_text(encoding="utf-8"), re.MULTILINE)
    if not m:
        raise RuntimeError(f"Could not find {name} in {MAKEFILE}")
    return m.group(1)


def code_version() -> str:
    """Return VERSION in the Makefile, with dots."""
    return make_variable("VERSION").replace("-", ".")


def citation_versions() -> dict[str, str]:
    """Return every version recorded in CITATION.cff and README.rst, keyed by where it is."""
    found = {}
    cff = yaml.safe_load(CITATION.read_text(encoding="utf-8"))
    found["CITATION.cff version"] = str(cff.get("version"))
    preferred = cff.get("preferred-citation")
    if isinstance(preferred, dict):
        found["CITATION.cff preferred-citation.version"] = str(preferred.get("version"))

    text = README.read_text(encoding="utf-8")
    for i, m in enumerate(PROSE_VERSION.finditer(text), start=1):
        found[f"README.rst prose citation (Version ...) #{i}"] = m.group(1).strip()
    for i, m in enumerate(BIBTEX_VERSION.finditer("\n".join(BIBTEX_SOFTWARE.findall(text))), start=1):
        found[f"README.rst BibTeX version #{i}"] = m.group(2).strip()
    return found


def changelog_top() -> tuple[str, str]:
    """Return (version, date) of the first release heading in CHANGELOG.rst."""
    m = CHANGELOG_HEADING.search(CHANGELOG.read_text(encoding="utf-8"))
    if not m:
        raise RuntimeError(f"no release heading like '0.6.1 (2026-01-05)' in {CHANGELOG}")
    return m.group(1), m.group(2)


def check(version: str, tag: str | None) -> list[str]:
    """Return a list of problems (empty when the tag, CHANGELOG and citations match the version)."""
    problems = []
    log_version, log_date = changelog_top()
    if log_version != version:
        problems.append(
            f"CHANGELOG.rst top entry is {log_version}, but VERSION is {version} "
            "(set VERSION in the Makefile, then run `make citation`)"
        )
    elif log_date == "unreleased":
        problems.append(f"CHANGELOG.rst entry for {version} is still '(unreleased)' (run `make citation`)")
    if tag is not None and tag.removeprefix("v") != version:
        problems.append(f"release tag {tag} does not match VERSION {version}")
    if make_variable("VERSION_DATE") != log_date:
        problems.append("VERSION_DATE in the Makefile is not the date in CHANGELOG.rst (run `make citation`)")
    found = citation_versions()
    if not any(k.startswith("README.rst BibTeX") for k in found):
        problems.append("README.rst has no BibTeX version field")
    for where, value in found.items():
        if value != version:
            problems.append(f"{where} is {value}, but VERSION is {version} (run `make citation`)")
    return problems


def update(version: str, date: str) -> None:
    """Write version and date into CITATION.cff and README.rst."""
    year = date[:4]

    cff = yaml.safe_load(CITATION.read_text(encoding="utf-8"))
    cff["version"] = version
    cff["date-released"] = date
    preferred = cff.get("preferred-citation")
    if isinstance(preferred, dict):
        preferred["version"] = version
        preferred["year"] = int(year)
    with CITATION.open("w", encoding="utf-8") as f:
        yaml.dump(cff, f, sort_keys=False, allow_unicode=True)

    text = README.read_text(encoding="utf-8")
    text = PROSE_YEAR.sub(lambda m: f"{m.group(1)}{year}{m.group(3)}", text)
    text = PROSE_VERSION.sub(f"(Version {version})", text)

    def update_software(entry: re.Match) -> str:
        """Return the BibTeX software entry with the new year and version."""
        text = BIBTEX_KEY_YEAR.sub(lambda m: f"{m.group(1)}{year}{m.group(3)}", entry.group())
        text = BIBTEX_YEAR.sub(lambda m: f"{m.group(1)}{year}{m.group(3)}", text)
        return BIBTEX_VERSION.sub(lambda m: f"{m.group(1)}{version}{m.group(3)}", text)

    text = BIBTEX_SOFTWARE.sub(update_software, text)
    README.write_text(text, encoding="utf-8")
    print(f"CITATION.cff and README.rst → version {version}, released {date}")

    text = MAKEFILE.read_text(encoding="utf-8")
    text = re.sub(r"^(VERSION_DATE\s*=\s*)\S+", rf"\g<1>{date}", text, flags=re.MULTILINE)
    MAKEFILE.write_text(text, encoding="utf-8")

    log_version, log_date = changelog_top()
    if log_version == version and log_date == "unreleased":
        heading = f"{version} ({date})"
        text = CHANGELOG.read_text(encoding="utf-8")
        text = CHANGELOG_HEADING.sub(f"{heading}\n{'-' * len(heading)}", text, count=1)
        CHANGELOG.write_text(text, encoding="utf-8")
        print(f"CHANGELOG.rst → {heading}")
    elif log_version != version:
        print(f"warning: CHANGELOG.rst top entry is {log_version}, not {version}; left unchanged", file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    """Parse arguments, then update or check the citation."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="only check; exit 1 on a mismatch")
    parser.add_argument("--tag", help="release tag that must match VERSION (with --check)")
    parser.add_argument("--date", help="release date YYYY-MM-DD (default: today)")
    args = parser.parse_args(argv)

    version = code_version()
    if args.check:
        problems = check(version, args.tag)
        for problem in problems:
            print(f"error: {problem}", file=sys.stderr)
        if not problems:
            print(f"VERSION, changelog, and citation all say {version}")
        return 1 if problems else 0

    date = args.date or datetime.date.today().isoformat()
    datetime.date.fromisoformat(date)  # reject malformed dates
    update(version, date)
    return 0


if __name__ == "__main__":
    sys.exit(main())
