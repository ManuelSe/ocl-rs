"""Read-only upstream comparison. Candidate content is never checked out or executed."""

import tempfile
from common import up, read, write, lock, require, run, output, local


def compare(ref):
    inventory = read("inventory/generated.json")
    base = lock["sha"]
    require(inventory["pin"] == base, "stale inventory")
    with tempfile.TemporaryDirectory() as tmp:
        run("git", "clone", "--bare", "--shared", "-q", up, tmp)

        def repo(*args):
            return output("git", "-C", tmp, *args)

        if ref:
            branch = ref
            head = repo("rev-parse", "--verify", "--end-of-options", ref + "^{commit}")
        else:
            remote = output(
                "git", "ls-remote", "--symref", lock["url"], "HEAD"
            ).splitlines()
            branch = remote[0].split()[1]
            repo("fetch", "--quiet", "--tags", lock["url"], branch)
            head = repo("rev-parse", "FETCH_HEAD")
        changes = repo("diff", "--name-status", "-M", base, head).splitlines()
        paths = {p for row in changes for p in row.split("\t")[1:]}
        sources = inventory["sources"]
        impacted = set(paths) & sources.keys()
        resources = inventory["resources"]
        for p in paths & resources.keys():
            impacted.update(resources[p]["consumers"])
        direct = sorted(impacted)
        while True:
            more = {
                s
                for s, r in sources.items()
                if impacted.intersection(r["dependencies"])
            }
            if more <= impacted:
                break
            impacted.update(more)
        symbols = sorted(
            k for k, v in inventory["api"].items() if v["source"] in direct
        )
        report = dict(
            base=base,
            head=head,
            branch=branch,
            changes=changes,
            commits=repo("rev-list", base + ".." + head).splitlines(),
            tags=repo("tag", "--merged", head, "--no-merged", base).splitlines(),
            build=sorted(
                p for p in paths if p.startswith(("pom.xml", "build", ".mvn", "mvnw"))
            ),
            resources=sorted(p for p in paths if p.startswith("src/main/resources/")),
            unmapped=sorted(paths - sources.keys() - resources.keys()),
            affectedPinnedSymbols=symbols,
            direct=direct,
            transitive=sorted(impacted - set(direct)),
            candidateHunks={
                p: [
                    l
                    for l in repo("diff", "-U0", base, head, "--", p).splitlines()
                    if l.startswith("@@")
                ]
                for p in sorted(paths)
                if p.endswith(".java")
            },
        )
        dest = local / "upstream.json"
        if not dest.exists() or read(dest) != report:
            write(dest, report)
        print(branch, head, len(changes), "changes", dest)
