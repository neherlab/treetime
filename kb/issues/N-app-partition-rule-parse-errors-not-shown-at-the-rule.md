# Parse errors of a partition rule are not shown at the rule

The web app shows the config problems of the schema check at the field of the partition rule that causes them: a rule with `cds: []` shows "Select one or more CDSs" in its row, and the controls are marked invalid. A rule that passes the schema check but fails the typed parse of the alignment item shows its error only in the Checks panel and in the preview. Example: a CDS label in two blocks of one rule (`cds: [[N], [N]]`) gives "the label N is listed more than once in one axis" in the Checks panel; the rule row shows only "0 partitions, 0 sites", and no control is marked invalid.

## Impact

The user sees which item has the error, but not which rule and which control of the item. In an item with several rules, the user must find the rule from the message text.

## Required change

The typed parse of an alignment item reports the rule number and the axis of the failing value (as the schema check reports a location), and the editor shows the message at that rule and marks its control invalid, through the same path as the schema problems. Parsing lives in `packages/app-commands/src/commands/shared/partition_rules.rs`; the editor shows field problems in `packages/app-web/src/analysis/PartitionRulesEditor.tsx`.
