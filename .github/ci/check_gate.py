"""Fail-closed parser for the complete own-package R CMD check log."""

from __future__ import annotations

##============================================================================##
# Imports and bounded incoming exceptions -----------------------------------
##============================================================================##

import json
import re
import sys
from pathlib import Path


SIBLINGS = {"bivrfexact", "fastesm", "fastbiodiv", "fastrelief"}


def incoming_allowed(lines: list[str]) -> tuple[bool, str]:
    """Allow only the four explicitly authorised CRAN-incoming cases."""
    dependency_block = False
    from_block = False
    for raw_line in lines:
        text = raw_line.strip()
        if not text:
            dependency_block = False
            from_block = False
            continue
        if text.startswith("Maintainer: ") or text == "New submission":
            continue
        if text in {
            "Strong dependencies not in the CRAN or BioC software repositories:",
            "Suggests or Enhances not in mainstream repositories:",
        }:
            dependency_block = True
            continue
        if dependency_block:
            names = re.findall(r"[A-Za-z][A-Za-z0-9.]*", text)
            if names and set(names) <= SIBLINGS:
                continue
            return False, f"Unapproved incoming dependency: {text}"
        if text == "Found the following (possibly) invalid URLs:":
            continue
        if text.startswith("URL: "):
            url = text[5:]
            if not (
                re.fullmatch(
                    r"https://github\.com/kkougiou/"
                    r"(?:bivrfexact|fastesm|fastbiodiv|fastrelief)(?:[/#?].*)?",
                    url,
                )
                or re.fullmatch(r"https://kkougiou\.github\.io/.*", url)
            ):
                return False, f"Unapproved URL: {url}"
            from_block = False
            continue
        if text.startswith("From: "):
            from_block = True
            continue
        if text in {"Status: 404", "Message: Not Found"}:
            from_block = False
            continue
        if from_block and raw_line.startswith("          ") and not re.search(
            r"https?://", text
        ):
            continue
        if re.fullmatch(r"Size of tarball: [0-9]+ bytes", text):
            continue
        return False, f"Unapproved incoming item: {text}"
    return True, ""


##============================================================================##
# Log inspection and strict gate --------------------------------------------
##============================================================================##


def inspect(path: Path) -> dict:
    lines = path.read_text(encoding="utf-8", errors="strict").splitlines()
    diagnostics = []
    for index, line in enumerate(lines):
        match = re.match(
            r"^\* checking (.*?) \.\.\. (?:\[[^]]+\] )?(ERROR|WARNING|NOTE)$",
            line,
        )
        if not match:
            continue
        end = next(
            (j for j in range(index + 1, len(lines)) if lines[j].startswith("* ")),
            len(lines),
        )
        section, level = match.groups()
        body = lines[index + 1 : end]
        permitted, reason = (
            incoming_allowed(body)
            if section == "CRAN incoming feasibility"
            else (False, "Non-incoming diagnostic")
        )
        diagnostics.append(
            {
                "section": section,
                "level": level,
                "permitted": permitted and level != "ERROR",
                "reason": reason,
            }
        )

    counts = {
        level: sum(item["level"] == level for item in diagnostics)
        for level in ("ERROR", "WARNING", "NOTE")
    }
    complete = any(line == "* DONE" for line in lines)
    pdf_manual = any(
        line.startswith("* checking PDF version of manual") and line.endswith("OK")
        for line in lines
    )
    html_manual = any(
        line.startswith("* checking HTML version of manual") and line.endswith("OK")
        for line in lines
    )
    detritus = any(
        line.startswith("* checking for non-standard things in the check directory")
        and line.endswith("OK")
        for line in lines
    )
    vignette = any(
        line.startswith("* checking re-building of vignette outputs")
        and line.endswith("OK") for line in lines
    )
    passed = (
        complete
        and pdf_manual
        and html_manual
        and detritus
        and vignette
        and all(item["permitted"] for item in diagnostics)
    )
    return {
        "path": str(path),
        "gate": "PASS" if passed else "FAIL",
        "counts": counts,
        "pdf_manual": pdf_manual,
        "html_manual": html_manual,
        "detritus": detritus,
        "vignette": vignette,
        "complete": complete,
        "diagnostics": diagnostics,
    }


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("Usage: check_gate.py <rcmdcheck-log> [<log> ...]")
    results = [inspect(Path(argument)) for argument in sys.argv[1:]]
    print(json.dumps(results, indent=2))
    raise SystemExit(0 if all(item["gate"] == "PASS" for item in results) else 1)
