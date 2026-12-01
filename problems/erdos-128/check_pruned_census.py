"""Build and run the sparse-set pruning test against a prepared TriangleRamsey 1.1 tree."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


def run(source, order, size, budget):
    assert 3 <= size <= order < 32 and 0 <= budget <= size*(size-1)//2
    original = (source/"triangleramsey.c").read_bytes()
    assert sha256(original).hexdigest() == "3cf8f186766d1eaeec0dfb600c454e848823bfdbcb7f5a95a9729a7773b4bed3"
    assert sha256((source/"triangleramsey.h").read_bytes()).hexdigest() == (
        "f97451ab3ee8b02e611115163720c95c1d0317f29b72263256e7cca11345b91e")
    text = original.decode()
    signature = "static void\nconstruct(int call_nauty) {"
    count = "    number_of_graphs_generated[nv]++;"
    final = "    return(EXIT_SUCCESS);"
    for marker in (signature, count, final):
        assert text.count(marker) == 1
    text = text.replace(signature, '#include "census_prune.h"\n' + signature)
    text = text.replace(count, '    if (contains_sparse_set()) return;\n' + count)
    text = text.replace(final, '    for (int i=3;i<=maxnv;++i)\n'
                        '        fprintf(stderr,"sparse %d %llu %llu\\n",i,examined[i],discarded[i]);\n' + final)
    local = Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path/"triangleramsey.c").write_text(text)
        program = path/"verify"
        deps = [source/f for f in ("nauty.c", "nautil.c", "naugraph.c", "schreier.c", "naurng.c")]
        subprocess.run(["cc", "-O3", "-DMAXN=1024", "-DWORDSIZE=32", f"-DSPARSE_SIZE={size}",
                        f"-DSPARSE_BUDGET={budget}", "-I", source, "-I", local, *deps,
                        path/"triangleramsey.c", "-o", program], check=True)
        result = subprocess.run([program, str(order)], cwd=path, capture_output=True, check=True)
        log = result.stderr.decode()
        counts = [tuple(map(int, row)) for row in re.findall(r"^sparse (\d+) (\d+) (\d+)$", log, re.M)]
        assert [n for n, _, _ in counts] == list(range(3, order+1))
        for n, visited, pruned in counts:
            print(n, visited, pruned, visited-pruned)
        if result.stdout or counts[-1][1] != counts[-1][2]:
            raise ValueError(f"A {order}-vertex graph survived the test")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("order", type=int)
    parser.add_argument("size", type=int)
    parser.add_argument("budget", type=int)
    args = parser.parse_args()
    run(args.source.resolve(), args.order, args.size, args.budget)
