import shutil
from datetime import date
from pathlib import Path

import pytest

from primaschema.cli import (
    add_contributor,
    add_target_organism,
    add_vendor,
    app,
    remove_contributor,
    remove_target_organism,
    update_date_added,
    update_date_created,
    update_license,
)
from primaschema.schema.info import (
    PrimerSchemeContributor,
    PrimerSchemeTargetOrganism,
    PrimerSchemeVendor,
)
from primaschema.schema.primer_scheme import PrimerScheme

data_dir = Path("test/data")
FIXTURE = "auto-normalisation/test/400/v2.0.0"


def _copy_scheme(tmp_path: Path, rel_path: str) -> Path:
    src = data_dir / rel_path
    dest = tmp_path / rel_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(src, dest)
    return dest


def test_add_contributor_persists(tmp_path):
    """add_contributor appends a new contributor to info.json and persists it."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    before = PrimerScheme.model_validate_json(info_path.read_text())
    add_contributor(
        info_path, PrimerSchemeContributor(primer_scheme_contributor_name="Alice")
    )
    after = PrimerScheme.model_validate_json(info_path.read_text())
    assert (
        len(after.primer_scheme_contributor)
        == len(before.primer_scheme_contributor) + 1
    )
    assert after.primer_scheme_contributor[-1].primer_scheme_contributor_name == "Alice"


def test_remove_contributor_persists(tmp_path):
    """remove_contributor removes the contributor at the given index from info.json."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    before = PrimerScheme.model_validate_json(info_path.read_text())
    remove_contributor(info_path, 0)
    after = PrimerScheme.model_validate_json(info_path.read_text())
    assert (
        len(after.primer_scheme_contributor)
        == len(before.primer_scheme_contributor) - 1
    )


def test_add_vendor_persists(tmp_path):
    """add_vendor appends a new vendor to info.json and persists it."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    before = PrimerScheme.model_validate_json(info_path.read_text())
    add_vendor(info_path, PrimerSchemeVendor(primer_scheme_vendor_name="NewCo"))
    after = PrimerScheme.model_validate_json(info_path.read_text())
    assert len(after.primer_scheme_vendor) == len(before.primer_scheme_vendor) + 1
    assert after.primer_scheme_vendor[-1].primer_scheme_vendor_name == "NewCo"


def test_add_target_organism_persists(tmp_path):
    """add_target_organism appends a new organism to info.json and persists it."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    before = PrimerScheme.model_validate_json(info_path.read_text())
    add_target_organism(
        info_path,
        PrimerSchemeTargetOrganism(primer_scheme_target_organism_name="Test virus"),
    )
    after = PrimerScheme.model_validate_json(info_path.read_text())
    assert (
        len(after.primer_scheme_target_organism)
        == len(before.primer_scheme_target_organism) + 1
    )
    assert (
        after.primer_scheme_target_organism[-1].primer_scheme_target_organism_name
        == "Test virus"
    )


def test_remove_target_organism_persists(tmp_path):
    """remove_target_organism removes the organism at the given index from info.json."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    before = PrimerScheme.model_validate_json(info_path.read_text())
    remove_target_organism(info_path, 0)
    after = PrimerScheme.model_validate_json(info_path.read_text())
    assert (
        len(after.primer_scheme_target_organism)
        == len(before.primer_scheme_target_organism) - 1
    )


def test_update_date_created_persists(tmp_path):
    """update_date_created writes the new date_created value to info.json."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    update_date_created(info_path, date(2023, 6, 15))
    ps = PrimerScheme.model_validate_json(info_path.read_text())
    assert ps.primer_scheme_creation_date == date(2023, 6, 15)


def test_update_date_added_persists(tmp_path):
    """update_date_added writes the new date_added value to info.json."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    update_date_added(info_path, date(2024, 3, 1))
    ps = PrimerScheme.model_validate_json(info_path.read_text())
    assert ps.primer_scheme_submission_date == date(2024, 3, 1)


def test_update_license_persists_and_updates_readme(tmp_path):
    """update_license writes the new SPDX license to info.json and updates README.md."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    update_license(info_path, "Apache-2.0")
    ps = PrimerScheme.model_validate_json(info_path.read_text())
    assert ps.primer_scheme_license == "Apache-2.0"
    readme = (info_path.parent / "README.md").read_text()
    assert "https://spdx.org/licenses/Apache-2.0.html" in readme


@pytest.mark.parametrize(
    "cli_value,expected",
    [
        ("MIT", "MIT"),
        ("bsd-3-clause", "BSD-3-Clause"),
        ("APACHE-2.0", "Apache-2.0"),
        ("gpl-3.0-only", "GPL-3.0-only"),
        ("AGPL-3.0-or-later", "AGPL-3.0-or-later"),
    ],
)
def test_update_license_cli_case_insensitive(tmp_path, cli_value, expected):
    """`primaschema modify update-license` works via Cyclopts with mixed-case SPDX inputs."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    app(
        ["modify", "update-license", str(info_path), cli_value],
        exit_on_error=False,
        print_error=False,
        result_action="return_value",
    )
    ps = PrimerScheme.model_validate_json(info_path.read_text())
    assert ps.primer_scheme_license == expected
    readme = (info_path.parent / "README.md").read_text()
    assert f"https://spdx.org/licenses/{expected}.html" in readme


def test_update_license_cli_rejects_deprecated_gnu_id(tmp_path):
    """`primaschema modify update-license` rejects bare GPL-3.0 with an explicit hint."""
    info_path = _copy_scheme(tmp_path, FIXTURE) / "info.json"
    with pytest.raises(Exception, match="GPL-3.0-only or GPL-3.0-or-later"):
        app(
            ["modify", "update-license", str(info_path), "GPL-3.0"],
            exit_on_error=False,
            print_error=False,
        )
