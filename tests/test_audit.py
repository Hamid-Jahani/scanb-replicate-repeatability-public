import pytest


def test_review_preflight_requires_response_and_cleared_second_round(tmp_path):
    from scanb.audit import verify_review

    review = tmp_path / 'review'
    review.mkdir()
    reviewers = ('statistical', 'genomics', 'explainability', 'reproducibility')
    for name in reviewers:
        (review / f'round1_{name}.md').write_text('First review', encoding='utf-8')
        (review / f'round2_{name}.md').write_text('Open major issues: 0\n', encoding='utf-8')
    with pytest.raises(ValueError, match='response_round1'):
        verify_review(tmp_path)

    (review / 'response_round1.md').write_text('Response', encoding='utf-8')
    statistical = review / 'round2_statistical.md'
    statistical.write_text('Open major issues: 1\n', encoding='utf-8')
    with pytest.raises(ValueError, match='statistical'):
        verify_review(tmp_path)

    statistical.write_text('Open major issues: 0\n', encoding='utf-8')
    (review / 'round1_genomics.md').write_text('  \n', encoding='utf-8')
    with pytest.raises(ValueError, match='round1_genomics'):
        verify_review(tmp_path)

    (review / 'round1_genomics.md').write_text('First review', encoding='utf-8')
    verify_review(tmp_path)


def test_audit_traces_each_number_used_in_abstract_and_results(tmp_path):
    from scanb.audit import section_number_trace

    sections = tmp_path / 'manuscript/sections'
    sections.mkdir(parents=True)
    (sections / 'abstract.tex').write_text(r'Tumors \res{development_n}', encoding='utf-8')
    (sections / 'results.tex').write_text(r'Pairs \res{pairs_qc_n}; tumors \res{development_n}; dose ERR \res{dose_err}', encoding='utf-8')
    numbers = {'pairs_qc_n': 8, 'development_n': 20, 'dose_err': 0.02, 'unused_key': 2}
    sources = {'pairs_qc_n': 'pair_qc.csv', 'development_n': 'work/ingest.json',
               'dose_err': 'dose_response.csv', 'unused_key': 'work/ingest.json'}
    rows = section_number_trace(tmp_path, numbers, sources)
    assert rows == [
        ('development_n', 20, 'Abstract, Results', 'work/ingest.json', 'src/scanb/io_geo.py'),
        ('dose_err', 0.02, 'Results', 'dose_response.csv', 'src/scanb/noise.py'),
        ('pairs_qc_n', 8, 'Results', 'pair_qc.csv', 'src/scanb/qc.py'),
    ]
    with pytest.raises(ValueError, match='pairs_qc_n'):
        section_number_trace(tmp_path, {'development_n': 20, 'dose_err': 0.02}, sources)
