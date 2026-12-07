"""CLI helper for validating mzQC JSON files with pymzqc."""

from __future__ import annotations

import argparse
from pathlib import Path

from mzqc import MZQCFile
from mzqc.SemanticCheck import SemanticCheck
from mzqc.SyntaxCheck import SyntaxCheck


def validate_mzqc_file(file_path: str | Path) -> bool:
    """Validate an mzQC JSON file for syntax and semantic conformance.

    Returns True when no syntax or semantic errors are reported.
    """
    content = Path(file_path).read_text(encoding="utf-8")

    syntax_result = SyntaxCheck().validate(content)
    schema_messages = syntax_result.get("schema validation", [])
    has_syntax_issues = not (
        isinstance(schema_messages, list) and "success" in schema_messages
    )
    if has_syntax_issues:
        print("Syntax issues found:")
        print(syntax_result)
        return False
    print("Syntax check: PASSED (0 issues found)")

    print("-" * 30)

    try:
        mzqc_obj = MZQCFile.JsonSerialisable.from_json(content)
    except (ValueError, TypeError, AttributeError, KeyError) as exc:
        print(f"Deserialization failed: {exc}")
        return False

    semantic = SemanticCheck(mzqc_obj)
    semantic.validate()
    has_semantic_issues = any(len(errors) > 0 for errors in semantic.values())
    if has_semantic_issues:
        print("Semantic issues found:")
        print(semantic)
        return False
    print("Semantic check: PASSED (0 issues found)")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description="Validate an mzQC JSON file.")
    parser.add_argument("file_path", type=Path, help="Path to the .mzQC file to validate.")
    args = parser.parse_args()
    return 0 if validate_mzqc_file(args.file_path) else 1


if __name__ == "__main__":
    raise SystemExit(main())
