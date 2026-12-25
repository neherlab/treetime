# Alphabet config validation messages print byte values and whole character sets

`fn AlphabetConfig.validate()` in [packages/treetime/src/alphabet/alphabet_config.rs#L60-L157](../../packages/treetime/src/alphabet/alphabet_config.rs#L60-L157) rejects an invalid custom alphabet with a message that does not name the offending character in a form that the user wrote:

- Duplicate canonical characters print as byte values: `ACAT` gives `Canonical set contains duplicates: 65`, not `A`, because the code joins the `u8` values of `canonical` ([#L90-L95](../../packages/treetime/src/alphabet/alphabet_config.rs#L90-L95)). Duplicate ambiguous keys have the same defect ([#L98-L103](../../packages/treetime/src/alphabet/alphabet_config.rs#L98-L103))
- A gap or unknown character inside the canonical set lists the whole canonical set instead of the offending character: `AC-T` gives `Canonical set contains 'gap' character: "-", "A", "C", "T"` ([#L120-L128](../../packages/treetime/src/alphabet/alphabet_config.rs#L120-L128)). The ambiguous-key variants list every ambiguous key as a byte value: an ambiguous key `-` gives `Ambiguous set contains 'gap' character: "45"` ([#L130-L138](../../packages/treetime/src/alphabet/alphabet_config.rs#L130-L138))
- A mapping to a non-canonical character prints its key as a byte value: `R => AX` gives `... but found: "82" => "X"` ([#L140-L153](../../packages/treetime/src/alphabet/alphabet_config.rs#L140-L153))

The table `test_alphabet_config_validate` in `packages/treetime/src/alphabet/__tests__/test_alphabet_config.rs` asserts these messages as they are, so a fix changes its expected values.

Fix direction: format each character as a character (`'A'`), and name only the characters that break the rule, for example `Canonical set contains duplicates: 'A'` and `Canonical set contains the gap character '-'`. The fix changes user-visible error text only, so it needs no decision entry.
