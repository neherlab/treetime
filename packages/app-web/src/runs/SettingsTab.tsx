import type { SettingSpec, SparseConfig } from "@neherlab/app-contracts";
import { useLocale } from "@neherlab/app-ui/i18n";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { documentedDefault, effectiveValue } from "@neherlab/app-ui/settings/config";
import { groupedSpecs } from "@neherlab/app-ui/settings/groups";
import { defaultText } from "@neherlab/app-ui/settings/help";
import { Button } from "@neherlab/design/ui/button";
import { CopyButton } from "@neherlab/design/ui/copy-button";
import { Label } from "@neherlab/design/ui/label";
import { Switch } from "@neherlab/design/ui/switch";
import { Table, TableBody, TableCell, TableHead, TableHeader, TableRow } from "@neherlab/design/ui/table";
import { cn } from "cn";
import { Fragment, useMemo, useState } from "react";
import RotateCcw from "~icons/lucide/rotate-ccw";

import { CodeLineView, keyedLines } from "../analysis/CodePanel";
import { OptionToggle } from "../components/OptionToggle";
import { Panel } from "../components/Panel";
import type { CodeFormat } from "../preferences/schema";
import { useVersionInfo } from "../queries/hooks";
import type { Run } from "../store/runs";
import { useRerun } from "./useRerun";

const CODE_FORMATS: ReadonlyArray<{ value: CodeFormat; label: string }> = [
  { value: "cli", label: "CLI" },
  { value: "yaml", label: "YAML" },
];

export function SettingsTab({ run }: { run: Run }) {
  const locale = useLocale();
  const settings = commandSettings(run.command);
  const specs = settings.settings;
  const config: SparseConfig = run.config;
  const [changedOnly, setChangedOnly] = useState(true);
  const [format, setFormat] = useState<CodeFormat>("cli");
  const rerun = useRerun(run);
  const changedKeys = useMemo(() => new Set(run.changedSettings), [run.changedSettings]);

  const groups = useMemo(
    () =>
      groupedSpecs(settings, specs).flatMap(([group, members]) => {
        const rows = members.filter((spec) => shownSetting(spec, config, changedOnly, changedKeys));

        return rows.length === 0 ? [] : [{ group, rows }];
      }),
    [changedKeys, changedOnly, config, settings, specs],
  );

  const changedCount = changedKeys.size;

  const { data: version } = useVersionInfo();
  const code = run.code;
  const lines = format === "cli" ? code.command_line : code.yaml;
  const text = format === "cli" ? code.command_line_text : code.yaml_text;

  return (
    <div className="grid gap-4 @5xl:grid-cols-[minmax(0,1fr)_32rem]">
      <Panel
        title="Settings used"
        hint={`${changedCount} ${changedCount === 1 ? "setting differs" : "settings differ"} from the defaults`}
        actions={
          <div className="flex items-center gap-2">
            <Switch id="settings-changed-only" checked={changedOnly} onCheckedChange={setChangedOnly} />
            <Label htmlFor="settings-changed-only">Changed only</Label>
          </div>
        }
      >
        <Table>
          <TableHeader>
            <TableRow>
              <TableHead>Setting</TableHead>
              <TableHead>Value</TableHead>
              <TableHead>Default</TableHead>
            </TableRow>
          </TableHeader>
          <TableBody>
            {groups.map(({ group, rows }) => (
              <Fragment key={group}>
                <TableRow className="bg-muted/50 hover:bg-muted/50">
                  <TableHead colSpan={3} scope="colgroup" className="h-7 text-xs">
                    {group}
                  </TableHead>
                </TableRow>
                {rows.map((spec) => {
                  const changed = changedKeys.has(spec.key);

                  return (
                    <TableRow key={spec.key} className={cn(changed && "bg-accent/60")}>
                      <TableCell className="whitespace-normal">
                        {changed && <span className="sr-only">Changed: </span>}
                        <span className={cn(changed && "font-bold")}>{spec.label}</span>{" "}
                        <code className="text-muted-foreground font-mono text-xs">{spec.flag}</code>
                      </TableCell>
                      <TableCell className="font-mono text-xs break-all whitespace-normal">
                        {defaultText(effectiveValue(config, spec), locale)}
                      </TableCell>
                      <TableCell className="text-muted-foreground font-mono text-xs whitespace-normal">
                        {spec.role === "setting" ? defaultText(documentedDefault(spec), locale) : ""}
                      </TableCell>
                    </TableRow>
                  );
                })}
              </Fragment>
            ))}
          </TableBody>
        </Table>
      </Panel>
      <div className="grid content-start gap-4">
        <Panel
          title="Reproduce"
          actions={
            <>
              <OptionToggle label="Format" value={format} onChange={setFormat} options={CODE_FORMATS} />
              <CopyButton text={text} label={format === "cli" ? "Copy the command" : "Copy the config"} />
            </>
          }
        >
          <div className="grid gap-2 p-3.5">
            <pre className="bg-muted/50 overflow-x-auto rounded-md border px-3 py-2.5 font-mono text-xs leading-relaxed">
              {keyedLines(lines).map(({ key, line, index }) => (
                <CodeLineView
                  key={key}
                  line={line}
                  continued={format === "cli" && index < lines.length - 1}
                  indent={format === "cli" && index > 0}
                />
              ))}
            </pre>
            <p className="text-muted-foreground text-xs">
              TreeTime {version?.version}. The command includes the outputs that the result views read.
            </p>
          </div>
        </Panel>
        <Button type="button" onClick={rerun}>
          <RotateCcw aria-hidden />
          Edit and run again
        </Button>
      </div>
    </div>
  );
}

function shownSetting(
  spec: SettingSpec,
  config: SparseConfig,
  changedOnly: boolean,
  changedKeys: ReadonlySet<string>,
): boolean {
  if (spec.role === "output") {
    return config[spec.key] !== undefined;
  }

  return !changedOnly || spec.role !== "setting" || changedKeys.has(spec.key);
}
