import pytest


def test_paper_number_lint_catches_inline_results_and_allows_macros():
    from scanb.paper import number_lint

    assert number_lint('ERR ranged from \\res{low} to \\res{high}.') == []
    assert number_lint('ERR was 1.2\\% and ICC was 0.99.') == ['1.2', '0.99']
    assert number_lint('Ki67 and Fig.~\\ref{fig:paired}.') == []


def test_paper_refuses_citation_absent_from_verified_metadata(tmp_path):
    from scanb.paper import verify_citations

    folder = tmp_path / 'literature'
    folder.mkdir()
    (folder / 'verified.csv').write_text('key\nverified\n')
    (folder / 'claims_map.csv').write_text('source_key\nverified\n')
    section = tmp_path / 'section.tex'
    section.write_text(r'Prior study \citep{verified,unknown}.')
    with pytest.raises(ValueError, match='unknown'):
        verify_citations(tmp_path, [section])
