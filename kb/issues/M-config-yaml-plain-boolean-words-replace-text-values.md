# YAML configs read a plain y, n, yes, no, on or off as a boolean also where the setting is text

The YAML reader of configuration files, settings files, and YAML values in command-line flags such as `--alignment` turns every plain (unquoted) scalar `y`, `n`, `yes`, `no`, `on` or `off`, in any letter case, into a boolean, except map keys. It does this without regard to the type that the setting expects. A text setting that holds one of these words therefore receives `false` or `true` and fails its check. Quoted words stay text.

Example: SARS-CoV-2 has a CDS `N` (nucleocapsid). The partition rule `cds: [N]` reads as `cds: [false]` and the configuration is rejected; `cds: ["N"]` works. The same happens to peptide labels, partition rule names, and alignment names.

## Location

- `struct PlainBooleanWords` and `fn boolean_word()` in `packages/app-commands/src/yaml.rs`: the deser layer that converts the words for every reader of `fn yaml_read_str()` and `fn yaml_value_read_str()`
- The layer exists because the YAML 1.2 reader (`deser-yaml`) reads only `true` and `false` as booleans, and the configurations of TreeTime keep accepting the YAML 1.1 words for boolean settings
- The error messages name the fix: the schema check (`packages/app-commands/src/config/schema_check.rs`) adds the hint `fn boolean_word_hint()` to a boolean found where text is expected, and the axis parser of the partition rules (`fn invalid_axis_message()` in `packages/app-commands/src/commands/shared/partition_rules.rs`) adds it to a boolean in a label list

## Comparison

- PyYAML, the common YAML library of Python tools, reads `yes`, `no`, `on`, `off`, `true` and `false` as booleans only in the forms lower case, capitalized, and upper case (`yes`, `Yes`, `YES`), and reads `y`, `Y`, `n`, `N` as text (`Resolver` bool pattern in `lib/yaml/resolver.py` of PyYAML). TreeTime v1 also converts the single letters and mixed case such as `yEs`

> [!IMPORTANT]
> **Decision required.** Text values that are boolean words fail unless quoted. Options:
>
> - Convert a word only where the schema of the setting accepts a boolean and no text. Every value that reads today keeps its meaning, and `cds: [N]` reads as text. Each reader must know the schema of the document: `fn load_config_document()` (`packages/app-commands/src/config/load.rs`), `fn check_config()` (`packages/app-backend/src/check_config.rs`), the pipeline runner (`packages/app-cli/src/cli/pipeline/runner.rs`), the data index (`packages/app-cli/src/data_index.rs`), the dataset reader (`packages/app-backend/src/datasets.rs`), the app settings store (`packages/app-backend/src/app_settings/store.rs`), and the parsers of YAML values in command-line flags: `fn parse_alignment_item()`, `fn parse_partitions_value()`, `fn parse_share_group()` (`packages/app-commands/src/commands/shared/`) and `fn parse_setting_value()` (`packages/app-commands/src/config/cli_value.rs`)
> - Convert only the words that PyYAML converts. `cds: [N]` reads as text, but `cds: [NO]` or a rule name `off` still become booleans, and a boolean setting written as `y` or `n` becomes an error
> - Keep the conversion and the hint in the error messages
