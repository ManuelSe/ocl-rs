import hashlib, sys, tarfile, time, urllib.error, urllib.request
from pathlib import Path

home = Path(".cache/apache-maven-3.9.9")
mvn = home.absolute() / "bin/mvn"


central = "https://repo.maven.apache.org/maven2/org/apache/maven/apache-maven/3.9.9/apache-maven-3.9.9-bin.tar.gz"
fallback = "https://archive.apache.org/dist/maven/maven-3/3.9.9/binaries/apache-maven-3.9.9-bin.tar.gz"


def download(archive):
    for attempt in range(4):
        try:
            urllib.request.urlretrieve(central if attempt < 3 else fallback, archive)
            return
        except urllib.error.HTTPError as error:
            error.close()
            if error.code not in (429, 502, 503, 504) or attempt == 3:
                raise
            delay = 5 * 2**attempt
            retry = error.headers.get("Retry-After")
            if retry is not None:
                # Do not retry early on an absolute date or an excessive delay.
                if not retry.isascii() or not retry.isdigit() or len(retry) > 3:
                    raise
                delay = max(delay, int(retry))
                if delay > 120:
                    raise
            print(
                f"Maven download HTTP {error.code}, retry in {delay}s", file=sys.stderr
            )
            time.sleep(delay)


def install():
    if mvn.exists():
        return
    home.parent.mkdir(exist_ok=True)
    archive = home.with_suffix(".9.tar.gz")
    download(archive)
    if (
        hashlib.sha512(archive.read_bytes()).hexdigest()
        != "a555254d6b53d267965a3404ecb14e53c3827c09c3b94b5678835887ab404556bfaf78dcfe03ba76fa2508649dca8531c74bca4d5846513522404d48e8c4ac8b"
    ):
        raise ValueError("Maven checksum")
    with tarfile.open(archive) as f:
        f.extractall(home.parent, filter="data")
