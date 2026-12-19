import hashlib, tarfile, urllib.request
from pathlib import Path

home = Path(".cache/apache-maven-3.9.9")
mvn = home.absolute() / "bin/mvn"


def install():
    if mvn.exists():
        return
    home.parent.mkdir(exist_ok=True)
    archive = home.with_suffix(".9.tar.gz")
    urllib.request.urlretrieve(
        "https://repo.maven.apache.org/maven2/org/apache/maven/apache-maven/3.9.9/apache-maven-3.9.9-bin.tar.gz",
        archive,
    )
    if (
        hashlib.sha512(archive.read_bytes()).hexdigest()
        != "a555254d6b53d267965a3404ecb14e53c3827c09c3b94b5678835887ab404556bfaf78dcfe03ba76fa2508649dca8531c74bca4d5846513522404d48e8c4ac8b"
    ):
        raise ValueError("Maven checksum")
    with tarfile.open(archive) as f:
        f.extractall(home.parent, filter="data")
