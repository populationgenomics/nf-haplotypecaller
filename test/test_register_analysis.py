"""bin/register_analysis.py: the command line -> create_new's arguments. cpg_utils isn't installed here, and isn't
needed: it's imported only when registering."""

import pytest
from register_analysis import parse_meta, parse_secondary, parser, registration

GVCF = 'gs://b/gvcf/CPG1.g.vcf.gz'


def test_the_command_line_becomes_create_news_arguments():
    args = parser().parse_args(
        [
            '--project', 'ds-test',
            '--output', GVCF,
            '--type', 'gvcf',
            '--secondary', f'index={GVCF}.tbi',
            '--sgs', 'CPG1',
            '--meta', '{"sequencing_type": "genome", "dragen_mode": false, "contamination": 0.0123}',
        ]
    )  # fmt: skip
    assert registration(args) == {
        'project': 'ds-test',
        'output': GVCF,
        'analysis_type': 'gvcf',
        'secondary': {'index': f'{GVCF}.tbi'},
        # the meta's values keep their JSON types
        'meta': {'sequencing_type': 'genome', 'dragen_mode': False, 'contamination': 0.0123},
        'sgs': ['CPG1'],
        'dry': False,
    }


def test_meta_and_secondary_files_are_optional():
    args = parser().parse_args(['--project', 'ds', '--output', GVCF, '--type', 'gvcf', '--sgs', 'CPG1', '--dry'])
    assert registration(args) == {
        'project': 'ds',
        'output': GVCF,
        'analysis_type': 'gvcf',
        'secondary': {},
        'meta': {},
        'sgs': ['CPG1'],
        'dry': True,
    }


def test_a_secondary_path_may_hold_an_equals_sign():
    assert parse_secondary(['a=gs://b/x=1.txt', 'b=gs://b/y']) == {'a': 'gs://b/x=1.txt', 'b': 'gs://b/y'}


@pytest.mark.parametrize('pairs', [['gs://b/x'], ['=gs://b/x'], ['a='], ['a=gs://b/x', 'a=gs://b/y']])
def test_a_bad_secondary_file_fails(pairs):
    with pytest.raises(ValueError, match='Secondary file'):
        parse_secondary(pairs)


@pytest.mark.parametrize('text', ['[1, 2]', '"false"', '0.01'])
def test_meta_must_be_a_json_object(text):
    with pytest.raises(ValueError, match='must be a JSON object'):
        parse_meta(text)
