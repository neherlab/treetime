import type {
  WebCommand,
  JsonValue,
  RecordFieldSpec,
  SettingKind,
  SettingOption,
  SettingSpec,
  SparseConfig,
} from "@neherlab/app-contracts";
import { isJsonObject, isString, sameJson, withSetting } from "@neherlab/app-ui/settings/json";
import { formatList, parseList } from "@neherlab/app-ui/settings/lists";
import { Button } from "@neherlab/design/ui/button";
import { Input } from "@neherlab/design/ui/input";
import { NativeSelect, NativeSelectOption } from "@neherlab/design/ui/native-select";
import { Switch } from "@neherlab/design/ui/switch";
import { ToggleGroup, ToggleGroupItem } from "@neherlab/design/ui/toggle-group";
import { Tooltip, TooltipContent, TooltipTrigger } from "@neherlab/design/ui/tooltip";
import { cn } from "cn";
import { createContext, use, useCallback, useMemo, useState } from "react";
import { GridList, GridListItem } from "react-aria-components";
import { useController, useWatch } from "react-hook-form";
import Plus from "~icons/lucide/plus";
import Trash from "~icons/lucide/trash-2";

import { useVersionInfo } from "../queries/hooks";
import { baseName, pathList } from "../settings/inputs";
import {
  DEFAULT_SHARING,
  EVERY_PARTITION,
  GIVEN_GROUPS,
  OTHER_VALUE,
  paramsValue,
  sharedParams,
  sharingMode,
  sharingValue,
} from "../settings/shareGroups";
import { AlignmentItemsEditor } from "./AlignmentItemsEditor";
import { settingFieldId } from "./fieldIds";
import { toFormValue, type FormConfig } from "./formValues";
import { switchVariant, withField } from "./nestedValues";
import { NumberInput } from "./NumberInput";
import { PathPicker } from "./PathPicker";
import { TemplateFiles } from "./TemplateFiles";
import {
  foreignMethods,
  methodParams,
  offeredMethods,
  unavailableMethod,
  paramsProblems,
  selectedOnly,
  TREE_BUILDER_KEY,
  withMethodField,
} from "./treeBuilderParams";

const CONTROL_HEIGHT = "h-8";

const NO_EXTENSIONS: readonly string[] = [];

const FREE_VALUE = "#value";

const NO_RECORD: SparseConfig = {};

const SWITCH_ON = "on";

const SWITCH_OFF = "off";

const InvalidPaths = createContext<ReadonlySet<string>>(new Set());

const SHARED_PARAMS_FIELD = "params";

const NO_OPTIONS: SettingOption[] = [];

interface Prompted {
  prompt?: string | undefined;
}

interface ControlProps {
  command: WebCommand;
  spec: SettingSpec & Prompted;
  label: string;
  className: string | undefined;
}

type EditedSetting = Pick<
  RecordFieldSpec,
  "nullable" | "options" | "item_kind" | "examples" | "documented_default" | "fields" | "variants" | "tag"
> &
  Prompted;

interface EditorProps {
  id: string | undefined;
  path: string;
  label: string;
  setting: EditedSetting;
  value: JsonValue | undefined;
  set: (next: JsonValue) => void;
  unset: () => void;
  onKeyDown: ((event: React.KeyboardEvent) => void) | undefined;
  onBlur: (() => void) | undefined;
  invalid: boolean;
  className: string | undefined;
}

const EDITORS: Record<SettingKind, (props: EditorProps) => React.ReactNode> = {
  switch: SwitchEditor,
  enum: EnumEditor,
  "enum-or-text": EnumOrTextEditor,
  integer: NumberEditor,
  number: NumberEditor,
  text: TextEditor,
  list: ListEditor,
  "enum-list": EnumListEditor,
  records: RecordsEditor,
  "alignment-items": ListEditor,
  "shared-params": SharedParamsEditor,
  "tree-builder-params": TreeBuilderParamsEditor,
  object: ObjectEditor,
  variants: VariantsEditor,
};

export function SettingControl({
  command,
  spec,
  label,
  className,
}: {
  command: WebCommand;
  spec: SettingSpec;
  label: string;
  className?: string | undefined;
}) {
  if (spec.role === "output") {
    return <OutputPathControl command={command} spec={spec} label={label} className={className} />;
  }

  if (spec.kind === "alignment-items") {
    return (
      <div className={cn("grid min-w-0 gap-2", className)}>
        <PathControl command={command} spec={spec} label={label} className={undefined} />
        <AlignmentItemsEditor command={command} settingKey={spec.key} />
      </div>
    );
  }

  if (spec.role === "input") {
    return <PathControl command={command} spec={spec} label={label} className={className} />;
  }

  if (spec.role === "input-template") {
    return (
      <div className={cn("grid min-w-0 gap-2", className)}>
        <ValueControl command={command} spec={spec} label={label} className={undefined} />
        <TemplateFiles settingKey={spec.key} label={label} />
      </div>
    );
  }

  if (spec.key === TREE_BUILDER_KEY) {
    return <TreeBuilderControl command={command} spec={spec} label={label} className={className} />;
  }

  return <ValueControl command={command} spec={spec} label={label} className={className} />;
}

function PathControl({ spec, label, className }: ControlProps) {
  const { value } = useSetting(spec);
  const paths = pathList(value);

  return (
    <div className={cn("flex min-w-0 items-center gap-2", className)}>
      <span
        id={settingFieldId(spec.key)}
        className="min-w-0 flex-1 truncate font-mono text-xs"
        title={paths.join("\n")}
      >
        {paths.length > 0 ? paths.map(baseName).join(", ") : "No file"}
      </span>
      <PathPicker
        settingKey={spec.key}
        title={label}
        extensions={NO_EXTENSIONS}
        list={spec.kind !== "text"}
        filled={paths.length > 0}
      />
    </div>
  );
}

function TreeBuilderControl({ command, spec, label, className }: ControlProps) {
  const { data: version } = useVersionInfo();
  const current = useWatch<FormConfig>({ name: spec.key });

  const offered = useMemo(
    () => ({
      ...spec,
      options: offeredMethods(spec.options, version?.tree_builders),
      prompt: "Choose a method",
    }),
    [spec, version?.tree_builders],
  );

  const unavailable = unavailableMethod(version?.tree_builders, current);

  if (unavailable === undefined) {
    return <ValueControl command={command} spec={offered} label={label} className={className} />;
  }

  return (
    <div className={cn("grid min-w-0 gap-1", className)}>
      <ValueControl command={command} spec={offered} label={label} className={undefined} />
      <p className="text-destructive text-xs">This build of TreeTime has no {unavailable}. Choose another method.</p>
    </div>
  );
}

function OutputPathControl({ spec, label, className }: ControlProps) {
  const { value, set, unset, onBlur, invalid } = useSetting(spec);

  const onChange = useCallback(
    (event: React.ChangeEvent<HTMLInputElement>) => (event.target.value === "" ? unset() : set(event.target.value)),
    [set, unset],
  );

  return (
    <Input
      id={settingFieldId(spec.key)}
      type="text"
      aria-label={label}
      aria-invalid={invalid}
      value={value === undefined ? "" : scalarText(value)}
      placeholder="Set by the app, shown in the command"
      onChange={onChange}
      onBlur={onBlur}
      className={cn(CONTROL_HEIGHT, className)}
    />
  );
}

function ValueControl({ spec, label, className }: ControlProps) {
  const { value, set, unset, onBlur, invalid } = useSetting(spec);
  const Editor = EDITORS[spec.kind];

  return (
    <Editor
      id={settingFieldId(spec.key)}
      path={spec.key}
      label={label}
      setting={spec}
      value={value}
      set={set}
      unset={unset}
      onBlur={onBlur}
      onKeyDown={undefined}
      invalid={invalid}
      className={className}
    />
  );
}

function SwitchEditor(props: EditorProps) {
  const { id, label, setting, value, set, onKeyDown, className } = props;

  if (setting.nullable) {
    return <OptionalSwitchEditor {...props} />;
  }

  return (
    <Switch
      id={id}
      aria-label={label}
      checked={value === true}
      onCheckedChange={set}
      onKeyDown={onKeyDown}
      className={className}
    />
  );
}

function OptionalSwitchEditor({ id, label, setting, value, set, unset, invalid, onKeyDown, className }: EditorProps) {
  const onChange = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) =>
      event.target.value === "" ? unset() : set(event.target.value === SWITCH_ON),
    [set, unset],
  );

  return (
    <NativeSelect
      id={id}
      size="sm"
      aria-label={label}
      aria-invalid={invalid}
      value={value === undefined ? "" : value === true ? SWITCH_ON : SWITCH_OFF}
      onChange={onChange}
      onKeyDown={onKeyDown}
      className={className}
    >
      <NativeSelectOption value="">{switchUnsetText(setting)}</NativeSelectOption>
      <NativeSelectOption value={SWITCH_ON}>On</NativeSelectOption>
      <NativeSelectOption value={SWITCH_OFF}>Off</NativeSelectOption>
    </NativeSelect>
  );
}

function switchUnsetText(setting: EditedSetting): string {
  return setting.documented_default === undefined
    ? "Default"
    : `Default: ${setting.documented_default === true ? "On" : "Off"}`;
}

function EnumEditor({ id, label, setting, value, set, unset, invalid, onKeyDown, className }: EditorProps) {
  const onChange = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => (event.target.value === "" ? unset() : set(event.target.value)),
    [set, unset],
  );

  const text = value === undefined ? "" : scalarText(value);
  const unoffered = text === "" || setting.options.some((option) => option.value === text) ? undefined : text;

  return (
    <NativeSelect
      id={id}
      size="sm"
      aria-label={label}
      aria-invalid={invalid}
      value={text}
      onChange={onChange}
      onKeyDown={onKeyDown}
      className={className}
    >
      {setting.nullable && <NativeSelectOption value="">{unsetText(setting)}</NativeSelectOption>}
      {setting.options.map((option) => (
        <NativeSelectOption key={option.value} value={option.value} title={option.help}>
          {option.value}
        </NativeSelectOption>
      ))}
      {unoffered !== undefined && (
        <NativeSelectOption value={unoffered} disabled>
          {unoffered} (unavailable)
        </NativeSelectOption>
      )}
    </NativeSelect>
  );
}

function EnumOrTextEditor({
  id,
  label,
  setting,
  value,
  set,
  unset,
  onBlur,
  invalid,
  onKeyDown,
  className,
}: EditorProps) {
  const text = value === undefined ? "" : scalarText(value);
  const isOption = setting.options.some((option) => option.value === text);
  const selected = value === undefined ? "" : isOption ? text : FREE_VALUE;
  const example = setting.examples[0];

  const onSelect = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => {
      const next = event.target.value;

      if (next === "") {
        unset();
      } else if (next === FREE_VALUE) {
        set(example ?? "");
      } else {
        set(next);
      }
    },
    [example, set, unset],
  );

  const onText = useCallback((event: React.ChangeEvent<HTMLInputElement>) => set(event.target.value), [set]);

  return (
    <div className={cn("flex min-w-0 items-center gap-2", className)}>
      <NativeSelect
        id={id}
        size="sm"
        aria-label={label}
        aria-invalid={invalid}
        value={selected}
        onChange={onSelect}
        onKeyDown={onKeyDown}
      >
        {setting.nullable && <NativeSelectOption value="">{unsetText(setting)}</NativeSelectOption>}
        {setting.options.map((option) => (
          <NativeSelectOption key={option.value} value={option.value} title={option.help}>
            {option.value}
          </NativeSelectOption>
        ))}
        <NativeSelectOption value={FREE_VALUE}>Value</NativeSelectOption>
      </NativeSelect>
      {selected === FREE_VALUE && (
        <Input
          type="text"
          aria-label={`${label} value`}
          aria-invalid={invalid}
          value={text}
          placeholder={example === undefined ? "" : `For example ${scalarText(example)}`}
          onChange={onText}
          onKeyDown={onKeyDown}
          onBlur={onBlur}
          className={cn(CONTROL_HEIGHT, "w-28 font-mono")}
        />
      )}
    </div>
  );
}

function NumberEditor({ id, label, setting, value, set, unset, onBlur, invalid, onKeyDown, className }: EditorProps) {
  const onValueChange = useCallback(
    (next: number | string | undefined) => (next === undefined ? unset() : set(next)),
    [set, unset],
  );

  return (
    <NumberInput
      id={id}
      aria-label={label}
      aria-invalid={invalid}
      value={value}
      placeholder={setting.nullable ? unsetText(setting) : ""}
      onValueChange={onValueChange}
      onKeyDown={onKeyDown}
      onBlur={onBlur}
      className={cn(CONTROL_HEIGHT, "font-mono", className)}
    />
  );
}

function TextEditor({ id, label, setting, value, set, unset, onBlur, invalid, onKeyDown, className }: EditorProps) {
  const onChange = useCallback(
    (event: React.ChangeEvent<HTMLInputElement>) =>
      event.target.value === "" && setting.nullable ? unset() : set(event.target.value),
    [set, setting.nullable, unset],
  );

  return (
    <Input
      id={id}
      type="text"
      aria-label={label}
      aria-invalid={invalid}
      value={value === undefined ? "" : scalarText(value)}
      placeholder={setting.nullable ? unsetText(setting) : ""}
      onChange={onChange}
      onKeyDown={onKeyDown}
      onBlur={onBlur}
      className={cn(CONTROL_HEIGHT, className)}
    />
  );
}

function ListEditor({ id, label, setting, value, set, unset, invalid, onKeyDown, className }: EditorProps) {
  const [text, setText] = useState(() => formatList(value));
  const shown = sameJson(parseList(text, setting.item_kind), value) ? text : formatList(value);

  const onChange = useCallback(
    (event: React.ChangeEvent<HTMLInputElement>) => {
      setText(event.target.value);
      const items = parseList(event.target.value, setting.item_kind);

      if (items.length === 0 && setting.nullable) {
        unset();
      } else {
        set(items);
      }
    },
    [set, setting.item_kind, setting.nullable, unset],
  );

  return (
    <Input
      id={id}
      type="text"
      aria-label={label}
      aria-invalid={invalid}
      value={shown}
      placeholder={setting.item_kind === "string" ? "Values, separated by spaces" : "Numbers, separated by spaces"}
      onChange={onChange}
      onKeyDown={onKeyDown}
      className={cn(CONTROL_HEIGHT, "font-mono", className)}
    />
  );
}

function EnumListEditor({ id, label, setting, value, set, onKeyDown, className }: EditorProps) {
  const selected = useMemo(() => (Array.isArray(value) ? value.map(scalarText) : []), [value]);

  const onValueChange = useCallback(
    (next: string[]) => set(setting.options.flatMap((option) => (next.includes(option.value) ? [option.value] : []))),
    [set, setting.options],
  );

  return (
    <ToggleGroup
      id={id}
      aria-label={label}
      multiple
      variant="outline"
      size="sm"
      spacing={1}
      value={selected}
      onValueChange={onValueChange}
      onKeyDown={onKeyDown}
      className={cn("flex-wrap", className)}
    >
      {setting.options.map((option) => (
        <EnumListOption key={option.value} option={option} />
      ))}
    </ToggleGroup>
  );
}

function EnumListOption({ option }: { option: SettingOption }) {
  return (
    <ToggleGroupItem value={option.value} title={option.help} className="h-7 px-2 font-mono text-xs">
      {option.value}
    </ToggleGroupItem>
  );
}

function SharedParamsEditor(props: EditorProps) {
  const { id, label, setting, value, set, invalid, onKeyDown, className } = props;
  const mode = sharingMode(value, setting.options);
  const params = setting.fields.find((field) => field.key === SHARED_PARAMS_FIELD)?.options ?? NO_OPTIONS;
  const paramSetting = useMemo(() => ({ ...setting, options: params }), [params, setting]);
  const selected = useMemo(() => sharedParams(value), [value]);

  const onChange = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) =>
      set(
        sharingValue(
          event.target.value,
          params.slice(0, 1).map((option) => option.value),
        ),
      ),
    [params, set],
  );

  const onParams = useCallback(
    (next: JsonValue) => {
      const chosen = Array.isArray(next) ? next.flatMap((param) => (isString(param) ? [param] : [])) : [];

      if (chosen.length > 0) {
        set(paramsValue(chosen));
      }
    },
    [set],
  );

  return (
    <div className={cn("flex min-w-0 flex-col gap-2", className)}>
      <NativeSelect
        id={id}
        size="sm"
        aria-label={label}
        aria-invalid={invalid}
        value={mode}
        onChange={onChange}
        onKeyDown={onKeyDown}
        className="self-start"
      >
        <NativeSelectOption value={DEFAULT_SHARING}>Default groups</NativeSelectOption>
        {setting.options.map((option) => (
          <NativeSelectOption key={option.value} value={option.value} title={option.help}>
            {option.value}
          </NativeSelectOption>
        ))}
        <NativeSelectOption value={EVERY_PARTITION}>Every partition with model infer</NativeSelectOption>
        <NativeSelectOption value={GIVEN_GROUPS}>Groups</NativeSelectOption>
        {mode === OTHER_VALUE && (
          <NativeSelectOption value={OTHER_VALUE} disabled>
            Other value
          </NativeSelectOption>
        )}
      </NativeSelect>
      {mode === EVERY_PARTITION && (
        <EnumListEditor
          {...props}
          id={undefined}
          label={`${label}, parameters`}
          setting={paramSetting}
          value={selected}
          set={onParams}
          className={undefined}
        />
      )}
      {mode === GIVEN_GROUPS && <RecordsEditor {...props} id={undefined} className={undefined} />}
      {mode === OTHER_VALUE && (
        <span className="text-destructive text-xs">The form cannot edit this value: {JSON.stringify(value)}</span>
      )}
    </div>
  );
}

function TreeBuilderParamsEditor({ id, path, label, setting, value, set, unset, className }: EditorProps) {
  const selected = useWatch<FormConfig>({ name: TREE_BUILDER_KEY });
  const variant = setting.variants.find((candidate) => candidate.value === selected);
  const method = variant?.value;
  const record = useMemo(() => methodParams(value, method), [method, value]);
  const foreign = useMemo(() => foreignMethods(value, method), [method, value]);
  const problems = useMemo(() => paramsProblems(path, value), [path, value]);
  const invalidPaths = useMemo(() => new Set(problems.map((problem) => problem.path)), [problems]);

  const update = useCallback(
    (next: SparseConfig | undefined) => (next === undefined ? unset() : set(next)),
    [set, unset],
  );

  const setField = useCallback(
    (key: string, next: JsonValue | undefined) => {
      if (method !== undefined) {
        update(withMethodField(value, method, key, next));
      }
    },
    [method, update, value],
  );

  const removeForeign = useCallback(() => update(selectedOnly(value, method)), [method, update, value]);

  return (
    <div className={cn("grid min-w-0 gap-2", className)}>
      {variant === undefined ? (
        <span {...(id === undefined ? {} : { id })} className="text-muted-foreground text-xs">
          Choose a tree builder to set its parameters
        </span>
      ) : (
        <InvalidPaths value={invalidPaths}>
          <FieldsEditor
            id={id}
            path={`${path}.${variant.value}`}
            label={`${label}, ${variant.value}`}
            fields={variant.fields}
            record={record}
            setField={setField}
            onKeyDown={undefined}
          />
        </InvalidPaths>
      )}
      {foreign.length > 0 && (
        <div role="alert" className="flex items-start gap-2">
          <span className="text-destructive text-xs">
            The run rejects the parameters of {foreign.join(", ")}, because{" "}
            {isString(selected) ? `the tree builder is ${selected}` : "no tree builder is chosen"}
          </span>
          <Button type="button" variant="outline" size="sm" onClick={removeForeign}>
            Remove
          </Button>
        </div>
      )}
      {problems.map((problem) => (
        <p key={`${problem.path}: ${problem.text}`} className="text-destructive text-xs">
          {problem.path}: {problem.text}
        </p>
      ))}
    </div>
  );
}

function ObjectEditor({ id, path, label, setting, value, set, unset, onKeyDown, className }: EditorProps) {
  const record = isJsonObject(value) ? value : NO_RECORD;

  const setField = useCallback(
    (key: string, next: JsonValue | undefined) => {
      const updated = withField(record, key, next);

      if (updated === undefined) {
        unset();
      } else {
        set(updated);
      }
    },
    [record, set, unset],
  );

  return (
    <FieldsEditor
      id={id}
      path={path}
      label={label}
      fields={setting.fields}
      record={record}
      setField={setField}
      onKeyDown={onKeyDown}
      className={className}
    />
  );
}

function VariantsEditor({ id, path, label, setting, value, set, unset, invalid, onKeyDown, className }: EditorProps) {
  const tag = setting.tag ?? "";
  const record = isJsonObject(value) ? value : NO_RECORD;
  const chosen = record[tag];
  const variant = setting.variants.find((candidate) => candidate.value === chosen);

  const onChange = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => {
      const next = setting.variants.find((candidate) => candidate.value === event.target.value);

      if (next === undefined) {
        unset();
      } else {
        set(switchVariant(record, tag, next));
      }
    },
    [record, set, setting.variants, tag, unset],
  );

  const setField = useCallback(
    (key: string, next: JsonValue | undefined) => set(withSetting(record, key, next)),
    [record, set],
  );

  return (
    <div className={cn("flex min-w-0 flex-col gap-2", className)}>
      <NativeSelect
        id={id}
        size="sm"
        aria-label={label}
        aria-invalid={invalid}
        value={variant?.value ?? ""}
        onChange={onChange}
        onKeyDown={onKeyDown}
        className="self-start"
      >
        {setting.nullable && <NativeSelectOption value="">{unsetText(setting)}</NativeSelectOption>}
        {setting.variants.map((option) => (
          <NativeSelectOption key={option.value} value={option.value} title={option.help}>
            {option.value}
          </NativeSelectOption>
        ))}
      </NativeSelect>
      {variant !== undefined && variant.fields.length > 0 && (
        <FieldsEditor
          id={undefined}
          path={path}
          label={label}
          fields={variant.fields}
          record={record}
          setField={setField}
          onKeyDown={onKeyDown}
        />
      )}
    </div>
  );
}

function FieldsEditor({
  id,
  path,
  label,
  fields,
  record,
  setField,
  onKeyDown,
  className,
}: {
  id: string | undefined;
  path: string;
  label: string;
  fields: RecordFieldSpec[];
  record: SparseConfig;
  setField: (key: string, next: JsonValue | undefined) => void;
  onKeyDown: ((event: React.KeyboardEvent) => void) | undefined;
  className?: string | undefined;
}) {
  return (
    <fieldset
      {...(id === undefined ? {} : { id })}
      aria-label={label}
      className={cn("grid min-w-0 gap-2 border-l pl-3", className)}
    >
      {fields.map((field) => (
        <FieldControl
          key={field.key}
          field={field}
          path={`${path}.${field.key}`}
          owner={label}
          value={record[field.key]}
          setField={setField}
          onKeyDown={onKeyDown}
        />
      ))}
    </fieldset>
  );
}

function unsetText(setting: EditedSetting): string {
  if (setting.prompt !== undefined) {
    return setting.prompt;
  }

  return setting.documented_default === undefined ? "Not set" : `Default: ${scalarText(setting.documented_default)}`;
}

function RecordsEditor({ id, path, label, setting, value, set, unset, invalid, className }: EditorProps) {
  const records = useMemo(() => (Array.isArray(value) ? value.filter(isJsonObject) : []), [value]);
  const rows = useMemo(() => records.map((record, index) => ({ id: index, record })), [records]);

  const update = useCallback(
    (next: SparseConfig[]) => (next.length === 0 && setting.nullable ? unset() : set(next)),
    [set, setting.nullable, unset],
  );

  const setField = useCallback(
    (index: number, key: string, next: JsonValue | undefined) =>
      update(records.map((record, position) => (position === index ? withSetting(record, key, next) : record))),
    [records, update],
  );

  const remove = useCallback(
    (index: number) => update(records.filter((_, position) => position !== index)),
    [records, update],
  );

  const add = useCallback(() => update([...records, {}]), [records, update]);

  const dependencies = useMemo(
    () => [setting.fields, path, label, setField, remove],
    [setting.fields, path, label, setField, remove],
  );

  const renderRow = useCallback(
    (row: RecordRow) => (
      <RecordItem row={row} fields={setting.fields} path={path} label={label} setField={setField} remove={remove} />
    ),
    [label, path, remove, setField, setting.fields],
  );

  return (
    <div className={cn("flex min-w-0 flex-col gap-2", className)}>
      <GridList
        {...(id === undefined ? {} : { id })}
        aria-label={label}
        items={rows}
        dependencies={dependencies}
        layout="stack"
        keyboardNavigationBehavior="tab"
        disallowTypeAhead
        renderEmptyState={renderNoEntries}
        data-invalid={invalid || undefined}
        className="data-invalid:border-destructive flex flex-col gap-2 rounded-md border p-2 outline-none"
      >
        {renderRow}
      </GridList>
      <Button type="button" variant="outline" size="sm" onClick={add} className="self-start">
        <Plus aria-hidden />
        Add entry
      </Button>
    </div>
  );
}

function RecordItem({
  row,
  fields,
  path,
  label,
  setField,
  remove,
}: {
  row: RecordRow;
  fields: RecordFieldSpec[];
  path: string;
  label: string;
  setField: (index: number, key: string, next: JsonValue | undefined) => void;
  remove: (index: number) => void;
}) {
  const entry = `${label} entry ${row.id + 1}`;
  const onRemove = useCallback(() => remove(row.id), [remove, row.id]);

  const setRowField = useCallback(
    (key: string, next: JsonValue | undefined) => setField(row.id, key, next),
    [row.id, setField],
  );

  return (
    <GridListItem
      id={row.id}
      textValue={entry}
      className="focus-visible:ring-ring/50 flex items-end gap-2 rounded-md outline-none focus-visible:ring-3"
    >
      {fields.map((field) => (
        <FieldControl
          key={field.key}
          field={field}
          path={`${path}.${row.id}.${field.key}`}
          owner={entry}
          value={row.record[field.key]}
          setField={setRowField}
          onKeyDown={keepKeysInField}
        />
      ))}
      <Tooltip>
        <TooltipTrigger
          render={
            <Button type="button" variant="ghost" size="icon-sm" aria-label={`Remove ${entry}`} onClick={onRemove}>
              <Trash aria-hidden />
            </Button>
          }
        />
        <TooltipContent>Remove this entry</TooltipContent>
      </Tooltip>
    </GridListItem>
  );
}

function FieldControl({
  field,
  path,
  owner,
  value,
  setField,
  onKeyDown,
}: {
  field: RecordFieldSpec;
  path: string;
  owner: string;
  value: JsonValue | undefined;
  setField: (key: string, next: JsonValue | undefined) => void;
  onKeyDown: ((event: React.KeyboardEvent) => void) | undefined;
}) {
  const set = useCallback((next: JsonValue) => setField(field.key, next), [field.key, setField]);
  const unset = useCallback(() => setField(field.key, undefined), [field.key, setField]);
  const invalid = use(InvalidPaths).has(path);
  const Editor = EDITORS[field.kind];

  return (
    <div className="flex min-w-0 flex-1 flex-col gap-1">
      <span className="text-muted-foreground text-xs" title={field.help}>
        {field.label}
      </span>
      <Editor
        id={undefined}
        path={path}
        label={`${field.label} of ${owner}`}
        setting={field}
        value={value}
        set={set}
        unset={unset}
        onBlur={undefined}
        onKeyDown={onKeyDown}
        invalid={invalid}
        className={undefined}
      />
    </div>
  );
}

function renderNoEntries() {
  return <span className="text-muted-foreground px-1 text-xs">No entries</span>;
}

function keepKeysInField(event: React.KeyboardEvent) {
  if (event.key !== "Tab") {
    event.stopPropagation();
  }
}

interface RecordRow {
  id: number;
  record: SparseConfig;
}

function scalarText(value: JsonValue): string {
  return Array.isArray(value) || isJsonObject(value) ? JSON.stringify(value) : `${value}`;
}

function useSetting(spec: SettingSpec) {
  const { field, fieldState } = useController<FormConfig>({ name: spec.key });
  const watched = useWatch<FormConfig>({ name: spec.key });
  const value = watched;
  const { onChange } = field;
  const set = useCallback((next: JsonValue) => onChange(toFormValue(next)), [onChange]);
  const unset = useCallback(() => onChange(undefined), [onChange]);

  return { value, set, unset, onBlur: field.onBlur, invalid: fieldState.error !== undefined };
}
