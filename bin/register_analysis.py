#!/usr/bin/env python3

"""
Record a published file as a Metamist analysis, with cpg_utils.metamist_registration.create_new, as its CLI does,
but with the analysis meta given as one JSON object, so its values keep their types. The CLI's --meta k=v pairs
are all strings, so dragen_mode=false would be the string 'false', which is truthy.

Run by REGISTER_ANALYSIS (modules/local/register_analysis), in the cpg container: cpg_utils is imported only
when registering, so the argument handling can be tested without it.

    register_analysis.py --project ds --output gs://.../CPG1.g.vcf.gz --type gvcf \\
        --secondary index=gs://.../CPG1.g.vcf.gz.tbi --sgs CPG1 \\
        --meta '{"sequencing_type": "genome", "dragen_mode": false, "contamination": 0.01}'
"""

import json
from argparse import ArgumentParser, Namespace


def parse_secondary(pairs: list[str]) -> dict[str, str]:
    """key=path pairs -> {key: path}. A path may itself hold '='. Fails on a pair without one, or a repeated key."""
    secondary: dict[str, str] = {}
    for pair in pairs:
        key, sep, path = pair.partition('=')
        if not (sep and key and path):
            raise ValueError(f'Secondary file not given as key=path: {pair}')
        if key in secondary:
            raise ValueError(f'Secondary file key given twice: {key}')
        secondary[key] = path
    return secondary


def parse_meta(text: str) -> dict:
    """The analysis meta, a JSON object."""
    meta = json.loads(text)
    if not isinstance(meta, dict):
        raise ValueError(f'--meta must be a JSON object, got {text}')
    return meta


def registration(args: Namespace) -> dict:
    """create_new's keyword arguments."""
    return {
        'project': args.project,
        'output': args.output,
        'analysis_type': args.type,
        'secondary': parse_secondary(args.secondary),
        'meta': parse_meta(args.meta),
        'sgs': args.sgs,
        'dry': args.dry,
    }


def parser() -> ArgumentParser:
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--project', required=True, help='the Metamist project')
    cli.add_argument('--output', required=True, help='the primary file')
    cli.add_argument('--type', required=True, help='the analysis type')
    cli.add_argument('--secondary', nargs='*', default=[], help='secondary files, as key=path')
    cli.add_argument('--sgs', nargs='+', required=True, help='the SG IDs the analysis is of')
    cli.add_argument('--meta', default='{}', help='the analysis meta, as a JSON object')
    cli.add_argument('--dry', action='store_true', help='print the analysis, without registering it')
    return cli


def main(args: Namespace) -> None:
    from cpg_utils.metamist_registration import create_new  # noqa: PLC0415 - only in the cpg container

    create_new(**registration(args))


if __name__ == '__main__':
    main(parser().parse_args())
