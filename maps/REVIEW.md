# Review of the maps of an update

After an update, the pull request of the maps repository has a comment "Maps to check". It lists one card per cause that a person has to look at. The cards, the crops of the maps and the evidence are built by `maps/review.py` and kept on the branch `maps-review/<branch of the pull request>`, which holds one commit that is replaced at every run and is deleted when the pull request is closed.

## Cards

| Kind | Cause | Proposed |
|---|---|---|
| removed | the model removed a reaction, and no route of reactions joins its substrate to its product on the map any more | decide: leave the gap, draw a replacement, or raise a model issue |
| island | reactions are not connected to the rest of a map and were not isolated before; the card names the removed reactions that joined them, or says that the editor added them | decide |
| metabolite missing | a drawn reaction lacks one of its main metabolites | decide |
| invalid reference | the map names a reaction or gene that is not in the model | decide |
| relocated | the model moved a removed reaction to another compartment | accept when one counterpart with the same gene rule exists, otherwise check |

A card has an id (C01, ...), a key, the maps and reactions it concerns, a proposal with its reason, and crops of the map before and after (the reactions concerned are red). Below the cards, "Changes that no card lists" gives the reactions that lost all their gene boxes although the model gives them genes, and the maps whose area grew by more than 15%.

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
