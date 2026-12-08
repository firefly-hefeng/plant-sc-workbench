"""Install the open read-QC and droplet engines into a user-owned WSL environment."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from backend.starsolo import linux_path
from prepare_soupx_wsl import wsl, main as prepare_soupx


def prepare():
    runtime = ROOT / ".runtime"
    prepare_soupx()
    mamba = linux_path(runtime / "soupx-linux/micromamba")
    home = wsl(["sh","-c",'printf "%s" "$HOME"'],capture_output=True,text=True).stdout
    base = home + "/.local/share/plant-sc-workbench"
    prefix = base + "/core-1"
    published = ROOT / "resources/core-linux-lock.txt"
    wanted = ["fastqc=0.12.1", "multiqc=1.32", "bioconductor-dropletutils=1.30.0"]
    package_lock = ["-f",linux_path(published)] if published.is_file() else [
        "--override-channels","-c","conda-forge","-c","bioconda","--strict-channel-priority",*wanted]
    installed = subprocess.run(["wsl.exe","-e","test","-d",prefix+"/conda-meta"]).returncode==0
    if not installed:
        wsl([mamba,"create","-y","-r",base+"/mamba","-p",prefix,*package_lock])
    versions = {}
    for name, cmd in (("fastqc",["fastqc","--version"]),("multiqc",["multiqc","--version"]),
                      ("emptydrops",["Rscript","--vanilla","-e","library(DropletUtils);cat(as.character(packageVersion('DropletUtils')))"])):
        versions[name] = wsl([mamba,"run","-p",prefix,*cmd],capture_output=True,text=True).stdout.strip()
    for tool,ver in (("fastqc","0.12.1"),("multiqc","1.32"),("emptydrops","1.30.0")):
        if ver not in versions[tool]:
            raise RuntimeError(f"{tool}: {versions[tool]}")
    packages = wsl([mamba,"list","-p",prefix,"--explicit","--sha256"],capture_output=True,text=True).stdout
    records = [row.strip() for row in packages.splitlines() if row.startswith("https://")]
    if published.is_file():
        expected = [row.strip() for row in published.read_text().splitlines() if row.startswith("https://")]
        if sorted(expected)!=sorted(records):
            raise RuntimeError("Core packages differ from release lock")
    output = runtime/"core-linux"
    output.mkdir(exist_ok=True)
    (output/"installed-lock.txt").write_text("@EXPLICIT\n"+"\n".join(records)+"\n",encoding="utf8")
    identity={"prefix":prefix,"versions":versions,"backend":"WSL / conda-forge / Bioconda"}
    with tempfile.NamedTemporaryFile(mode="w",encoding="utf8",dir=output,delete=False) as f:
        json.dump(identity,f,indent=2)
    Path(f.name).replace(output/"runtime.json")
    print(json.dumps(identity))


if __name__=="__main__":
    prepare()
