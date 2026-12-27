import json
import shutil
import subprocess
from pathlib import Path

import pytest

import primaschema.validate as validate_module
from primaschema.schema.primer_scheme import PrimerScheme

DATA_DIR = Path("test/data")


def _copy_scheme(tmp_path: Path) -> Path:
    src = DATA_DIR / "auto-normalisation/test/400/v2.0.0"
    dest = tmp_path / "auto-normalisation/test/400/v2.0.0"
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(src, dest)
    return dest


def _run(cmd: list[str], cwd: Path = Path(".")) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, cwd=cwd, check=True, text=True, capture_output=True)


def test_validate_linkml_accepts_valid_info(tmp_path: Path):
    """LinkML validation passes for a valid scheme info.json."""
    scheme_dir = _copy_scheme(tmp_path)
    info_path = scheme_dir / "info.json"

    validate_module.validate_scheme_json_with_linkml(info_path)


def test_validate_linkml_rejects_missing_required_field(tmp_path: Path):
    """LinkML validation fails when a required info.json field is missing."""
    scheme_dir = _copy_scheme(tmp_path)
    info_path = scheme_dir / "info.json"

    data = json.loads(info_path.read_text())
    data.pop("primer_scheme_name", None)
    info_path.write_text(json.dumps(data))

    with pytest.raises(ValueError):
        validate_module.validate_scheme_json_with_linkml(info_path)


def test_validate_with_linkml_succeeds(tmp_path: Path):
    """Top-level validate succeeds when LinkML checks are enabled on valid input."""
    scheme_dir = _copy_scheme(tmp_path)
    info_path = scheme_dir / "info.json"

    validate_module.validate(
        info_path,
        additional_linkml=True,
        strict=False,
        fix=True,
    )


def test_validate_name_mismatch_raises(tmp_path: Path):
    """validate_name raises when directory path metadata disagrees with info.json."""
    src = DATA_DIR / "auto-normalisation/test/400/v2.0.0"
    dest = tmp_path / "wrong-name/400/v2.0.0"
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(src, dest)

    info_path = dest / "info.json"

    with pytest.raises(ValueError):
        validate_module.validate_name(info_path)


def test_validate_identifier_absent_does_not_raise(tmp_path: Path):
    """validate_identifier is a no-op when the file has no stored identifier."""
    scheme_dir = _copy_scheme(tmp_path)
    info_path = scheme_dir / "info.json"

    data = json.loads(info_path.read_text())
    data.pop("primer_scheme_identifier", None)
    info_path.write_text(json.dumps(data))

    validate_module.validate_identifier(info_path)


def test_validate_identifier_correct_does_not_raise(tmp_path: Path):
    """validate_identifier passes when the stored identifier matches the computed one."""
    scheme_dir = _copy_scheme(tmp_path)
    info_path = scheme_dir / "info.json"

    data = json.loads(info_path.read_text())
    data["primer_scheme_identifier"] = "test/400/v2.0.0"
    info_path.write_text(json.dumps(data))

    validate_module.validate_identifier(info_path)


def test_validate_identifier_wrong_raises(tmp_path: Path):
    """validate_identifier raises when the stored identifier disagrees with the computed one."""
    scheme_dir = _copy_scheme(tmp_path)
    info_path = scheme_dir / "info.json"

    data = json.loads(info_path.read_text())
    data["primer_scheme_identifier"] = "wrong/identifier/here"
    info_path.write_text(json.dumps(data))

    with pytest.raises(ValueError):
        validate_module.validate_identifier(info_path)


def test_validate_readme_missing_raises(tmp_path: Path):
    """validate_readme raises when README.md is absent."""
    scheme_dir = _copy_scheme(tmp_path)
    readme_path = scheme_dir / "README.md"
    readme_path.unlink()

    info_path = scheme_dir / "info.json"

    with pytest.raises(FileNotFoundError):
        validate_module.validate_readme(info_path)


def test_validate_hashes_non_normalisable_mismatch_raises(tmp_path: Path):
    """validate_hashes raises for a non-normalisable primer.bed checksum mismatch."""
    scheme_dir = _copy_scheme(tmp_path)
    info_path = scheme_dir / "info.json"
    primer_path = scheme_dir / "primer.bed"

    primer_scheme = PrimerScheme.model_validate_json(info_path.read_text())

    primer_lines = primer_path.read_text().splitlines()
    header_lines = [line for line in primer_lines if line.startswith("#")]
    body_lines = [line for line in primer_lines if line and not line.startswith("#")]
    assert body_lines, "Expected at least one primer.bed record"

    updated_lines = header_lines + body_lines + [body_lines[0]]
    primer_path.write_text("\n".join(updated_lines) + "\n")

    with pytest.raises(ValueError):
        validate_module.validate_hashes(info_path, primer_scheme, fix=False)


def test_create_range_infos_all_pass_linkml(tmp_path: Path):
    """Create multiple schemes via CLI and ensure every generated info.json passes LinkML."""
    output_root = tmp_path / "generated-schemes"
    output_root.mkdir()

    bed_path = Path("test/data/dev-scheme/primer.bed")
    reference_path = Path("test/data/dev-scheme/reference.fasta")

    cases = [
        {
            "name": "batch-validate-a",
            "amplicon_size": "400",
            "version": "v1.0.0",
            "status": "DRAFT",
            "license": "CC0-1.0",
            "target_organism": "primer_scheme_target_organism_name=SARS-CoV-2,primer_scheme_target_organism_ncbi_taxon_id=2697049",
        },
        {
            "name": "batch-validate-b",
            "amplicon_size": "500",
            "version": "v1.1.0",
            "status": "TESTED",
            "license": "CC-BY-4.0",
            "target_organism": "primer_scheme_target_organism_name=Influenza A,primer_scheme_target_organism_ncbi_taxon_id=11320",
        },
        {
            "name": "batch-validate-c",
            "amplicon_size": "1200",
            "version": "v2.0.0",
            "status": "VALIDATED",
            "license": "CC-BY-SA-4.0",
            "target_organism": "primer_scheme_target_organism_name=Mpox virus,primer_scheme_target_organism_ncbi_taxon_id=10244",
        },
        {
            "name": "batch-validate-d",
            "amplicon_size": "800",
            "version": "v3.0.0",
            "status": "DEPRECATED",
            "license": "CC-BY-NC-ND-4.0",
            "target_organism": "primer_scheme_target_organism_name=Dengue virus,primer_scheme_target_organism_ncbi_taxon_id=12637",
        },
        {
            "name": "batch-validate-mit",
            "amplicon_size": "400",
            "version": "v1.0.0",
            "status": "VALIDATED",
            "license": "MIT",
            "target_organism": "primer_scheme_target_organism_name=SARS-CoV-2,primer_scheme_target_organism_ncbi_taxon_id=2697049",
        },
        {
            "name": "batch-validate-bsd",
            "amplicon_size": "400",
            "version": "v1.0.0",
            "status": "VALIDATED",
            "license": "BSD-3-Clause",
            "target_organism": "primer_scheme_target_organism_name=SARS-CoV-2,primer_scheme_target_organism_ncbi_taxon_id=2697049",
        },
        {
            "name": "batch-validate-apache",
            "amplicon_size": "400",
            "version": "v1.0.0",
            "status": "VALIDATED",
            "license": "Apache-2.0",
            "target_organism": "primer_scheme_target_organism_name=SARS-CoV-2,primer_scheme_target_organism_ncbi_taxon_id=2697049",
        },
        {
            "name": "batch-validate-gpl",
            "amplicon_size": "400",
            "version": "v1.0.0",
            "status": "VALIDATED",
            "license": "GPL-3.0-only",
            "target_organism": "primer_scheme_target_organism_name=SARS-CoV-2,primer_scheme_target_organism_ncbi_taxon_id=2697049",
        },
        {
            "name": "batch-validate-agpl",
            "amplicon_size": "400",
            "version": "v1.0.0",
            "status": "VALIDATED",
            "license": "AGPL-3.0-or-later",
            "target_organism": "primer_scheme_target_organism_name=SARS-CoV-2,primer_scheme_target_organism_ncbi_taxon_id=2697049",
        },
    ]

    for case in cases:
        _run(
            [
                "uv",
                "run",
                "primaschema",
                "create",
                "--primer-scheme-name",
                case["name"],
                "--amplicon-size",
                case["amplicon_size"],
                "--primer-scheme-version",
                case["version"],
                "--contributor",
                "primer_scheme_contributor_name=Validation Bot,primer_scheme_contributor_email=validation@example.org",
                "--target-organism",
                case["target_organism"],
                "--primer-scheme-development-status",
                case["status"],
                "--primer-scheme-license",
                case["license"],
                "--primer-scheme-creation-date",
                "2024-01-01",
                "--bed-path",
                str(bed_path),
                "--reference-path",
                str(reference_path),
                "--primer-schemes-path",
                str(output_root),
            ]
        )

    info_paths = sorted(output_root.rglob("info.json"))
    assert len(info_paths) == len(cases)

    for info_path in info_paths:
        PrimerScheme.model_validate_json(info_path.read_text())
        validate_module.validate_scheme_json_with_linkml(info_path)


# ---------------------------------------------------------------------------
# ValidationChecks — how much of a scheme directory is validated
# ---------------------------------------------------------------------------


def _copy_full_scheme(tmp_path: Path) -> Path:
    """Copy a scheme that has a README.md alongside its core files."""
    src = DATA_DIR / "primer-schemes/test-artic/400/v4.1.0"
    dest = tmp_path / "test-artic/400/v4.1.0"
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(src, dest)
    return dest


@pytest.mark.parametrize(
    "checks",
    [
        validate_module.ValidationChecks.INFO,
        validate_module.ValidationChecks.CORE,
        validate_module.ValidationChecks.FULL,
    ],
)
def test_validation_checks_all_scopes_pass_on_complete_scheme(tmp_path: Path, checks):
    """Every scope validates a scheme that has all of its files."""
    info_path = _copy_full_scheme(tmp_path) / "info.json"
    validate_module.validate(info_path, checks=checks)


def test_validation_checks_info_tolerates_missing_readme(tmp_path: Path):
    """`checks=INFO` validates a scheme with no README.md.

    `get` downloads only info.json, primer.bed and reference.fasta — README.md
    is generated by `create`/`rebuild` and is not fetched — so validating a
    downloaded scheme at FULL always failed on the absent README.
    """
    scheme_dir = _copy_full_scheme(tmp_path)
    (scheme_dir / "README.md").unlink()
    info_path = scheme_dir / "info.json"

    validate_module.validate(info_path, checks=validate_module.ValidationChecks.INFO)
    validate_module.validate(info_path, checks=validate_module.ValidationChecks.CORE)
    with pytest.raises(FileNotFoundError):
        validate_module.validate(
            info_path, checks=validate_module.ValidationChecks.FULL
        )


def test_validation_checks_full_still_catches_stale_readme(tmp_path: Path):
    """FULL rejects a README.md that no longer names the scheme."""
    scheme_dir = _copy_full_scheme(tmp_path)
    (scheme_dir / "README.md").write_text("# nothing useful here\n")
    info_path = scheme_dir / "info.json"

    validate_module.validate(info_path, checks=validate_module.ValidationChecks.CORE)
    with pytest.raises(ValueError, match="not found in README.md"):
        validate_module.validate(
            info_path, checks=validate_module.ValidationChecks.FULL
        )


def test_validation_checks_info_skips_core_files(tmp_path: Path):
    """INFO does not touch primer.bed, so a corrupt one passes."""
    scheme_dir = _copy_full_scheme(tmp_path)
    with (scheme_dir / "primer.bed").open("a") as bed:
        bed.write("MN908947.3\t1\t20\tbogus_1_LEFT\t1\t+\tACGT\n")
    info_path = scheme_dir / "info.json"

    validate_module.validate(info_path, checks=validate_module.ValidationChecks.INFO)
    with pytest.raises(Exception):
        validate_module.validate(
            info_path, checks=validate_module.ValidationChecks.CORE
        )


def test_validation_checks_default_is_full():
    """Omitting `checks` keeps the pre-existing behaviour."""
    import inspect

    default = inspect.signature(validate_module.validate).parameters["checks"].default
    assert default is validate_module.ValidationChecks.FULL


def test_cli_validate_checks_core_on_scheme_without_readme(tmp_path: Path):
    """`validate --checks core` succeeds via the CLI where the default fails."""
    import primaschema.cli as cli

    scheme_dir = _copy_full_scheme(tmp_path)
    (scheme_dir / "README.md").unlink()
    info_path = scheme_dir / "info.json"

    cli.validate(path=info_path, checks=validate_module.ValidationChecks.CORE)
    with pytest.raises(FileNotFoundError):
        cli.validate(path=info_path)
