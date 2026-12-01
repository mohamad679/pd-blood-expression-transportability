#!/usr/bin/env python3
"""Investigator-run E3 preflight. This script never prints participant rows.

Run only in the investigator's isolated local session, with the original DPC
approval email and the exact submitted amendment available locally. It checks
hashes and creates an E3-only execution authorization record. It does not fit
models or upload any data.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PRIVATE = Path.home() / "PPMI_private"
EXPECTED = {
    "scientific_code": "0f6b8eb24aa81158652d769fc39495ed3163241904b6d2428969833d68816157",
    "methods_amendment": "6947539f57182a92a75bc7ecc71a267a2184e5a2013875342a6156db89d30d39",
    "requirements": "dd6d9fc3d9b48da6740f63b8218fa1086f25b325fc2d832c3d8f3da218b9da00",
    "prepared_application_amendment": "f539ef4d5f7bd65a14d3b74b15dc8d85401ed04897743eb64b322ad480d6256f",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", required=True, type=Path,
                        help="Locked private input bundle on the investigator's isolated volume")
    parser.add_argument("--approval-email", required=True, type=Path,
                        help="Original DPC approval message saved locally as .eml")
    parser.add_argument("--submitted-amendment", required=True, type=Path,
                        help="Exact amendment attached to the approved request")
    parser.add_argument("--authorization-output", required=True, type=Path)
    parser.add_argument("--confirm-agent-isolation", action="store_true",
                        help="Investigator confirms the private input is inaccessible to AI agents")
    parser.add_argument("--confirm-submitted-document", action="store_true",
                        help="Investigator confirms this was the attachment approved by DPC")
    args = parser.parse_args()

    if not (args.confirm_agent_isolation and args.confirm_submitted_document):
        parser.error("Both investigator confirmations are required")
    for path in (args.bundle, args.approval_email, args.submitted_amendment):
        if not path.is_file() or path.is_symlink():
            parser.error("An input evidence file is missing or is a symbolic link")
    if args.approval_email.suffix.lower() != ".eml":
        parser.error("Save the original DPC approval email as an .eml file")

    for name, path in (
        ("scientific_code", ROOT / "revision/e03_ppmi_nested_cv.py"),
        ("methods_amendment", ROOT / "revision/PHASE_2_AMENDMENT_DRAFT.md"),
        ("requirements", ROOT / "requirements_glum_v3.lock.txt"),
        ("prepared_application_amendment", args.submitted_amendment),
    ):
        if sha256(path) != EXPECTED[name]:
            raise SystemExit(f"E3_PREFLIGHT_FAILED: {name} hash mismatch")

    binding_path = ROOT / "results/ppmi_prelock_input_binding_20261021.json"
    binding = json.loads(binding_path.read_text(encoding="utf-8"))
    if sha256(args.bundle) != binding["bundle_sha256"]:
        raise SystemExit("E3_PREFLIGHT_FAILED: locked bundle hash mismatch")

    source = ROOT / "private_data/phase2_anchor_20261022_v2/phase3_authorization.json"
    record = json.loads(source.read_text(encoding="utf-8"))
    record.update({
        "approved_analyses": ["E3"],
        "authorization_basis": (
            "Investigator supplied the original DPC approval email and confirmed "
            "the exact submitted amendment and technical isolation for a local, "
            "investigator-run E3 analysis. This does not replace manuscript review."
        ),
        "approved_application_evidence_sha256": sha256(args.approval_email),
        "approved_submitted_amendment_sha256": sha256(args.submitted_amendment),
        "e3_scientific_code_sha256": EXPECTED["scientific_code"],
        "e3_binding_sha256": sha256(binding_path),
        "e3_bundle_sha256": binding["bundle_sha256"],
        "investigator_confirmed_agent_isolation": True,
        "real_data_execution_allowed": True,
    })

    output = args.authorization_output.expanduser().resolve()
    if not output.is_relative_to(PRIVATE.resolve()):
        parser.error("The authorization record must stay under ~/PPMI_private")
    if output.exists():
        parser.error("Choose a fresh authorization-record path")
    output.parent.mkdir(parents=True, exist_ok=True)
    previous_umask = os.umask(0o077)
    try:
        with output.open("x", encoding="utf-8") as stream:
            json.dump(record, stream, indent=2, sort_keys=True)
            stream.write("\n")
    finally:
        os.umask(previous_umask)

    # This gate verifies the historical artifact audit and independent timestamp.
    from postlock_common import require_execution_authorization
    try:
        require_execution_authorization(output, analysis="E3")
    except Exception:
        output.unlink()
        raise
    print("E3_PREFLIGHT_PASSED: authorization record created privately")


if __name__ == "__main__":
    main()
