# Review of the maps of an update

After an update, the pull request of the maps repository has a comment "Maps to check". It lists one card per cause that a person has to look at. The cards, the crops of the maps and the evidence are built by `maps/review.py` and kept on the branch `maps-review/<branch of the pull request>`, which holds one commit that is replaced at every run and is deleted when the pull request is closed.

## Cards

Four kinds of card are shown, in the order in which a check is most likely to find something. Relocated, island and removed cards are not shown: connectivity of a pathway follows from the stoichiometric model, not from the drawing, and a relocated reaction follows the model. Their cards stay in `evidence.json`, without crops.

| Kind | Cause | Proposed |
|---|---|---|
| metabolite missing | a drawn reaction lacks one of its main metabolites | decide |
| invalid reference | the map names a reaction or gene that is not in the model; references that were already invalid in the previous map are not listed | decide |
| area changed | the area of a map grew or shrank by more than 15%; the crops show the whole map before and after | decide |
| gene boxes missing | the model gives a reaction genes and the map draws none of them; one card per map | decide |

A card has an id (C01, ...), a key, the maps and reactions it concerns, a proposal with its reason, and crops of the map before and after (the reactions concerned are red).

## Looking closer

`evidence.json` on the review branch has, for every card, the rows of the log of the map editor, the entries of the reactions in the previous and the new model (name, metabolites, gene rule, subsystems) and the crops. The rules of the editor are in `RULES.md`. A questionable card is investigated from its id: the change in the model (history of the reactions in the model repository, the counterpart in the new release) and the behaviour of the map editor (the rule that produced the log rows).

## Decisions

A decision is recorded in `review/decisions.yml` of the maps repository, in the pull request:

```yaml
- key: "relocated:MAR00040"
  decision: accept
  model: 2.2.0
  note: the counterpart MAR06782 has the same gene rule
```

`key` is the key of the card in `evidence.json`; `decision` is `accept`, `redraw` or `model issue`. A card with a decision for the release `model` is listed under "Decided" and not again. A decision for another release does not apply.
