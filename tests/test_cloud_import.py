"""Verify browser entrypoint without any installed SolarCookLab wheel."""
from pathlib import Path
import subprocess
import sys
import os


def test_source_checkout_app():
    root=Path(__file__).resolve().parents[1]
    code=(
        "from streamlit.testing.v1 import AppTest\n"
        f"app=AppTest.from_file({str(root/'streamlit_app.py')!r},default_timeout=90).run()\n"
        "assert not app.exception, app.exception\n"
        "assert not app.error, app.error\n"
        "import solarcooklab.radiation, solarcooklab.thermal, solarcooklab\n"
        f"assert solarcooklab.__file__.startswith({str(root/'src')!r}), solarcooklab.__file__\n"
    )
    env=os.environ.copy()
    env.pop("PYTHONPATH",None)
    result=subprocess.run([sys.executable,"-c",code],cwd=root,env=env,
                          capture_output=True,text=True,timeout=120)
    assert result.returncode==0,result.stdout+result.stderr
