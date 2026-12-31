from __future__ import annotations

import argparse
import json

from .registry import PROFILES, load_registry


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="varanno")
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("sources", help="list sources and whether a profile may use them")
    s.add_argument("--profile", choices=PROFILES, default="commercial")

    i = sub.add_parser("ingest", help="ingest a source file into a versioned bundle")
    i.add_argument("source", choices=["clinvar", "alphamissense"])
    i.add_argument("file")
    i.add_argument("--bundles", default="bundles")
    i.add_argument("--version")

    a = sub.add_parser("annotate", help="annotate a VCF against the bundles")
    a.add_argument("vcf")
    a.add_argument("--bundles", default="bundles")
    a.add_argument("--out", required=True, help=".parquet or .tsv")
    a.add_argument("--profile", choices=PROFILES, default="commercial")

    args = ap.parse_args(argv)
    if args.cmd == "sources":
        for name, src in load_registry().items():
            flag = "use " if src.allowed(args.profile) else "skip"
            print(f"{flag}  {name:14} {src.layer:22} {src.licence}")
    elif args.cmd == "ingest":
        from .ingest import alphamissense, clinvar
        mod = {"clinvar": clinvar, "alphamissense": alphamissense}[args.source]
        kw = {"version": args.version} if args.version else {}
        print(json.dumps(mod.ingest(args.file, args.bundles, **kw), indent=2))
    elif args.cmd == "annotate":
        from .annotate import annotate
        print(json.dumps(annotate(args.vcf, args.bundles, args.out, args.profile), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
