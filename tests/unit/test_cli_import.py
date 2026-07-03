from typer.testing import CliRunner

from asdkit.cli import app


def test_cli_help_imports_and_renders():
    result = CliRunner().invoke(app, ["--help"])
    assert result.exit_code == 0
    assert "Validation-first ASDKit co-scientist CLI" in result.output
    assert "candidates-score" in result.output
