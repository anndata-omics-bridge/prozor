from __future__ import annotations

from collections.abc import Sequence

import pytest

from prozor.inference.greedy import ProteinGroup, greedy_parsimony
from prozor.inference.ties import TieCandidate
from prozor.matching.annotation import annotate_peptides


class _UnexpectedResolver:
    def __call__(self, candidates: Sequence[TieCandidate]) -> TieCandidate:
        raise AssertionError(f"resolver should not receive {candidates!r}")


def test_indistinguishable_proteins_are_grouped_without_tie_resolution() -> None:
    inference = greedy_parsimony(
        [
            ("PEP1", "PROT1"),
            ("PEP1", "PROT2"),
            ("PEP2", "PROT1"),
            ("PEP2", "PROT2"),
        ],
        resolve_tie=_UnexpectedResolver(),
    )
    assert inference.groups[0].proteins == ["PROT1", "PROT2"]


def test_disjoint_equal_candidates_are_ordered_without_tie_resolution() -> None:
    result = greedy_parsimony(
        [("PEP1", "PROT_B"), ("PEP2", "PROT_A")],
        resolve_tie=_UnexpectedResolver(),
    )
    assert [group.protein_id for group in result] == ["PROT_A", "PROT_B"]


@pytest.mark.parametrize("subsume", [True, False])
def test_overlapping_nonidentical_tie_is_injected(subsume: bool) -> None:
    received: list[tuple[TieCandidate, ...]] = []

    def choose_b(candidates: Sequence[TieCandidate]) -> TieCandidate:
        received.append(tuple(candidates))
        return next(candidate for candidate in candidates if candidate.proteins == ("B",))

    result = greedy_parsimony(
        [
            ("p1", "A"),
            ("p2", "A"),
            ("p1", "B"),
            ("p3", "B"),
            ("p2", "C"),
            ("p4", "C"),
        ],
        resolve_tie=choose_b,
        subsume=subsume,
    )
    assert received
    assert [group.winning_proteins for group in result] == (
        [["C"], ["B"]] if subsume else [["B"], ["C"]]
    )
    groups = {group.winning_proteins[0]: group for group in result}
    assert groups["B"].subsumed_proteins == []
    assert groups["B"].peptides == ["p1", "p3"]
    assert groups["C"].subsumed_proteins == (["A"] if subsume else [])
    assert groups["C"].peptides == ["p2", "p4"]
    assert result.n_groups == 2


def test_resolver_must_return_a_received_candidate() -> None:
    def invent_candidate(_candidates: Sequence[TieCandidate]) -> TieCandidate:
        return TieCandidate(("INVENTED",), frozenset({"p1"}))

    with pytest.raises(ValueError, match="must return one of"):
        greedy_parsimony(
            [("p1", "A"), ("p2", "A"), ("p1", "B"), ("p3", "B")],
            resolve_tie=invent_candidate,
        )


def test_duplicate_and_input_order_do_not_change_result() -> None:
    edges = [("p1", "B"), ("p2", "A"), ("p2", "B"), ("p1", "B"), ("p3", "A")]
    result = greedy_parsimony(edges)
    assert result == greedy_parsimony(reversed(edges)) == greedy_parsimony(set(edges))
    assert [group.winning_proteins for group in result] == [["A"], ["B"]]
    assert [group.subsumed_proteins for group in result] == [[], []]


@pytest.mark.parametrize(
    ("extra_edges", "winners", "subsumed"),
    [
        ([], ["O43524"], ["A0A2Z4LIS9"]),
        ([("AALQTAPESADDSPSQLSK", "A0A2Z4LIS9")], ["A0A2Z4LIS9", "O43524"], []),
    ],
    ids=["strict_subset", "identical_evidence"],
)
def test_astral_winning_and_subsumed_proteins(
    extra_edges: list[tuple[str, str]], winners: list[str], subsumed: list[str]
) -> None:
    edges = [
        ("NAWGNLSYADLITR", "O43524"),
        ("NAWGNLSYADLITR", "A0A2Z4LIS9"),
        ("AALQTAPESADDSPSQLSK", "O43524"),
        *extra_edges,
    ]
    result = greedy_parsimony(edges)
    [group] = result.groups
    assert group.winning_proteins == winners
    assert group.subsumed_proteins == subsumed
    assert group.proteins == ["A0A2Z4LIS9", "O43524"]
    assert group.protein_id == "A0A2Z4LIS9;O43524"
    assert group.peptides == ["AALQTAPESADDSPSQLSK", "NAWGNLSYADLITR"]
    assert (result.n_groups, result.n_proteins, result.n_peptides) == (1, 2, 2)
    assert result.to_dict() == dict.fromkeys(group.peptides, "A0A2Z4LIS9;O43524")

    winner_only = greedy_parsimony(edges, subsume=False)
    [winner_group] = winner_only.groups
    assert winner_group.winning_proteins == winner_group.proteins == winners
    assert winner_group.subsumed_proteins == []
    assert winner_only.to_dict() == dict.fromkeys(group.peptides, ";".join(winners))


def test_protein_is_subsumed_when_its_last_peptide_is_assigned() -> None:
    result = greedy_parsimony(
        [
            ("p1", "A"),
            ("p2", "A"),
            ("p3", "A"),
            ("p4", "B"),
            ("p5", "B"),
            ("p6", "AA"),
            ("p7", "AA"),
            ("p1", "SHARED"),
            ("p4", "SHARED"),
            ("p5", "ZZZ"),
        ],
        resolve_tie=_UnexpectedResolver(),
    )
    assert [group.protein_id for group in result] == ["A", "B;SHARED;ZZZ", "AA"]
    assert [group.winning_proteins for group in result] == [["A"], ["B"], ["AA"]]
    assert [group.subsumed_proteins for group in result] == [[], ["SHARED", "ZZZ"], []]
    assert [group.peptides for group in result] == [["p1", "p2", "p3"], ["p4", "p5"], ["p6", "p7"]]
    assert (result.n_groups, result.n_proteins, result.n_peptides) == (3, 5, 7)


@pytest.mark.parametrize("subsume", [True, False])
def test_empty_edges_produce_empty_result(subsume: bool) -> None:
    result = greedy_parsimony([], subsume=subsume)
    assert result.groups == []
    assert result.to_dict() == {}
    assert result.n_groups == 0
    assert result.n_peptides == 0
    assert result.n_proteins == 0


def test_full_matching_and_inference_workflow_uses_edges() -> None:
    annotations = annotate_peptides(
        ["PEPTIDE", "SEQUENCER", "UNIQUE"],
        {
            "PROT_A": "MKPEPTIDESEQUENCER",
            "PROT_B": "MSEQUENCEROTHER",
            "PROT_C": "MXUNIQUEPEPTIDEX",
        },
    )
    edges = {(match.peptide, match.protein_id) for match in annotations}
    inference = greedy_parsimony(edges)
    assert inference.n_peptides == 3
    assert inference.groups[0].protein_id == "PROT_A;PROT_B"


def test_current_r_prozor_fixture_after_group_canonicalization() -> None:
    edges = [
        ("PEP1", "PROT_A"),
        ("PEP1", "PROT_B"),
        ("PEP1", "PROT_C"),
        ("PEP2", "PROT_A"),
        ("PEP2", "PROT_B"),
        ("PEP2", "PROT_C"),
        ("PEP3", "PROT_D"),
    ]
    assert greedy_parsimony(edges, subsume=False).to_dict() == {
        "PEP1": "PROT_A;PROT_B;PROT_C",
        "PEP2": "PROT_A;PROT_B;PROT_C",
        "PEP3": "PROT_D",
    }


def test_protein_group_properties() -> None:
    group = ProteinGroup(["P1", "P2"], ["PEP1", "PEP2"])
    assert group.winning_proteins == ["P1", "P2"]
    assert group.subsumed_proteins == []
    assert group.protein_id == "P1;P2"
    assert group.n_proteins == 2
    assert group.n_peptides == 2
