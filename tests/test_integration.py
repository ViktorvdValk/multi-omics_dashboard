"""Integrated page: warning for tests whose colour variable comes from the tested space itself."""
import integration as I

SAVED = {"Combined: skin + cer": ["Skin microbiome · lesional", "Ceramides · lesional"]}
parts_of = lambda s: SAVED.get(s, [s])


def test_metadata_variable_is_not_circular():
    assert I.circular_test(("Metadata", "meta", "severity"), "Ceramides · lesional", parts_of) == ""


def test_axis_of_the_same_space_is_circular():
    assert "by construction" in I.circular_test(("Ceramides · lesional", "axis", "PC1"), "Ceramides · lesional", parts_of)


def test_feature_of_a_view_in_a_combined_space_is_circular():
    spec = ("Skin microbiome · lesional", "feature", "Cutibacterium")
    assert "Skin microbiome · lesional" in I.circular_test(spec, "Combined: skin + cer", parts_of)


def test_feature_of_another_modality_is_not_circular():
    assert I.circular_test(("Gut microbiome", "feature", "Bacteroides"), "Combined: skin + cer", parts_of) == ""
