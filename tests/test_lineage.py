from seqhesion import lineage


def test_growth_keeps_the_id_and_new_inputs_do_not_count_against_it():
    old = {'A': {'a', 'b', 'c'}}
    new = {'x': {'a', 'b', 'c', 'n1', 'n2', 'n3', 'n4'}}
    inherit, rows = lineage.match(new, old)
    assert inherit == {'x': 'A'}
    assert rows[0]['jaccard'] == 1.0 and rows[0]['event'] == 'continued'


def test_a_split_keeps_the_id_only_for_a_majority_part():
    old = {'A': set('abcdefgh')}
    inherit, _ = lineage.match({'x': set('abcdef'), 'y': set('gh')}, old)
    assert inherit == {'x': 'A'}                       # 6/8 > 1/2
    inherit, rows = lineage.match({'x': set('abcd'), 'y': set('efgh')}, old)
    assert inherit == {}                               # 4/8 is not more than half: both new, A retired
    assert {r['event'] for r in rows} == {'born', 'retired'}


def test_nested_near_duplicates_each_keep_their_own():
    old = {'C': set('abcde'), 'P': set('abcdef')}
    new = {'c': set('abcde'), 'p': set('abcdef')}
    inherit, _ = lineage.match(new, old)
    assert inherit == {'c': 'C', 'p': 'P'}
    inherit, rows = lineage.match({'p': set('abcdef')}, old)   # the child vanished: the parent keeps its id
    assert inherit == {'p': 'P'}
    assert any(r['event'] == 'retired' and r['old'] == 'C' and r['new'] == 'p' for r in rows)


def test_minted_ids_are_reproducible_and_never_reused():
    a = lineage.mint('fp', ['i1', 'i2'], set())
    assert a == lineage.mint('fp', ['i2', 'i1'], set())
    assert len(a) == 9 and a[4] == '-'
    b = lineage.mint('fp', ['i1', 'i2'], {a})
    assert b != a and b.startswith(a.replace('-', '')[:4])


def test_a_parent_adding_only_unshared_inputs_does_not_take_the_childs_id():
    # the coarse parent adds input 'z', which the previous release held in no group: on the shared
    # inputs both new groups equal the old one; the exact one keeps the id
    old = {'OLD': {'a', 'b', 'c'}, 'OTHER': {'q', 'r'}}
    new = {(0, 1): {'a', 'b', 'c'}, (0, 9): {'a', 'b', 'c', 'z'}, (0, 2): {'q', 'r'}}
    inherit, _ = lineage.match(new, old)
    assert inherit[(0, 1)] == 'OLD' and (0, 9) not in inherit


def test_a_tip_whose_read_was_replaced_keeps_the_parent_with_its_id():
    # tip X's only read changed between releases (x_old gone, x_new added): on the shared inputs the
    # parent equals its child in both releases, and each parent has one input the other lacks; the
    # tip sets show which new group is which (20261218.01f gave the old parent's tip set a new id)
    old = {'C': {'a', 'e'}, 'P': {'a', 'e', 'x_old'}}
    new = {'c': {'a', 'e'}, 'p': {'a', 'e', 'x_new'}}
    old_tips = {'C': {'A', 'E'}, 'P': {'A', 'E', 'X'}}
    new_tips = {'c': {'A', 'E'}, 'p': {'A', 'E', 'X'}}
    inherit, _ = lineage.match(new, old, new_tips, old_tips)
    assert inherit == {'c': 'C', 'p': 'P'}
    inherit, _ = lineage.match(new, old)                   # without the tips both parents take the child
    assert inherit == {'c': 'C'}


def test_a_parent_regaining_a_childs_lost_tip_continues_it():
    # old C held tips A and X; X's read was replaced, and the new parent p holds A and X while the
    # new child c holds only A: p is C with the same tips, so p keeps C's id
    old = {'C': {'a', 'x_old'}}
    new = {'c': {'a'}, 'p': {'a', 'x_new'}}
    inherit, _ = lineage.match(new, old, {'c': {'A'}, 'p': {'A', 'X'}}, {'C': {'A', 'X'}})
    assert inherit == {'p': 'C'}


def test_closer_tips_do_not_break_a_tie_unless_identical():
    # old O ties at 2/3 with a part of it (4 of its 6 inputs) and with a larger group (all 6, plus
    # 3 inputs of Q and one new input n). The larger group's tips are closer to O's but not the
    # same, so the old rule stands: the candidate with fewer inputs outside the comparison wins
    old = {'O': set('abcdef'), 'Q': set('ghiq')}
    new = {'part': set('abcd'), 'big': set('abcdefghin')}
    old_tips = {'O': set('ABCDEF'), 'Q': set('GHIQ')}
    new_tips = {'part': set('ABCD'), 'big': set('ABCDEFN')}
    inherit, _ = lineage.match(new, old, new_tips, old_tips)
    assert inherit == lineage.match(new, old)[0] == {'part': 'O'}


def test_ties_between_keys_of_different_shapes_are_ordered():
    # a group key (component, node), a stem-node key (component, 'S', j) and a corpus key ('C', i) tie
    new = {(0, 1): {'a', 'b'}, (0, 'S', 0): {'a', 'b'}, ('C', 0): {'a', 'b'}}
    inherit, _ = lineage.match(new, {'OLD-0001': {'a', 'b'}})
    assert list(inherit.values()) == ['OLD-0001'] and len(inherit) == 1
