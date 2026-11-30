import pytest

from seqhesion import regions


def _intake(d, members):
    """A minimal intake: clust_0.90.uc for centroids A, B, C (a1 under A, b1 under B), the centroid
    edges (A-C at 87 links them, A-B at 84 does not), and the member links given."""
    uc = ['S\t0\t500\t*\t*\t*\t*\t*\tA;size=3\t*', 'H\t0\t480\t99.4\t+\t0\t0\t*\ta1;size=1\tA;size=3',
          'S\t1\t500\t*\t*\t*\t*\t*\tB;size=2\t*', 'H\t1\t500\t95.0\t+\t0\t0\t*\tb1;size=1\tB;size=2',
          'S\t2\t500\t*\t*\t*\t*\t*\tC;size=1\t*']
    (d / 'clust_0.90.uc').write_text('\n'.join(uc) + '\n')
    (d / 'cent90_graph.tsv').write_text('A;size=3\tC;size=1\t87.0\nA;size=3\tB;size=2\t84.0\n')
    if members is not None:
        (d / regions.MEMBER_LINKS).write_text(''.join(f'{q}\t{t}\t{i}\n' for q, t, i in members))


def test_centroid_edges_only_is_the_old_rule(tmp_path):
    _intake(tmp_path, None)
    assert regions.components(tmp_path, member_links=False) == [['A', 'C', 'a1'], ['B', 'b1']]


def test_a_member_matching_two_centroids_links_them(tmp_path):
    # a1 sits under A (cluster_fast's first accept) but matches B at 92%: A and B are one region
    _intake(tmp_path, [('a1;size=1', 'A;size=3', 99.4), ('a1;size=1', 'B;size=2', 92.0),
                       ('b1;size=1', 'B;size=2', 95.0)])
    assert regions.components(tmp_path) == [['A', 'B', 'C', 'a1', 'b1']]


def test_member_hits_to_the_own_centroid_change_nothing(tmp_path):
    _intake(tmp_path, [('a1', 'A', 99.4), ('b1', 'B', 95.0), ('A', 'A', 100.0)])
    assert regions.components(tmp_path) == regions.components(tmp_path, member_links=False)


def test_an_old_intake_without_member_links_is_refused(tmp_path):
    _intake(tmp_path, None)
    with pytest.raises(FileNotFoundError, match='no-member-links'):
        regions.components(tmp_path)
