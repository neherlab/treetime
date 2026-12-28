import type { AncestralResults, BranchMutations, RecurrentSite } from "@neherlab/app-contracts";
import { useLocale } from "@neherlab/app-ui/i18n";
import { CellText, DataTable, dataColumns } from "@neherlab/design/ui/data-table";
import { useMemo } from "react";

import { Panel, runTimeEntry, SummaryStrip, type SummaryEntry } from "../components/Panel";
import type { Run } from "../store/runs";
import { settingText } from "./settingText";
import { MissingTree, TreeView, type TreeData } from "./TreeView";

const branchColumn = dataColumns<BranchMutations>();

const BRANCH_COLUMNS = branchColumn.columns([
  branchColumn.accessor((row) => row.name, {
    id: "branch",
    header: "Branch above",
    meta: { width: "1fr", minWidth: 160 },
    cell: ({ row }) => (
      <CellText
        text={row.original.tips === 1 ? row.original.name : `${row.original.name} (${row.original.tips} samples)`}
      />
    ),
  }),
  branchColumn.accessor((row) => row.mutations.length, {
    id: "count",
    header: "Mutations",
    meta: { width: 100, numeric: true },
  }),
  branchColumn.accessor((row) => row.mutations.join(" "), {
    id: "list",
    header: "List",
    meta: { width: "2fr", minWidth: 200 },
    cell: ({ getValue }) => <span className="font-mono whitespace-normal">{getValue()}</span>,
  }),
]);

const siteColumn = dataColumns<RecurrentSite>();

const SITE_COLUMNS = siteColumn.columns([
  siteColumn.accessor((row) => row.position, {
    id: "position",
    header: "Position",
    meta: { width: "1fr", numeric: true },
  }),
  siteColumn.accessor((row) => row.branches, {
    id: "branches",
    header: "Branches",
    meta: { width: "1fr", numeric: true },
  }),
]);

const COUNT_SORT = [{ id: "count", desc: true }];

const BRANCHES_SORT = [{ id: "branches", desc: true }];

export function AncestralResultsView({
  run,
  data,
  tree,
}: {
  run: Run;
  data: AncestralResults;
  tree: TreeData | undefined;
}) {
  const branches = data.branches;
  const sites = data.recurrent_sites;
  const total = data.mutations;
  const locale = useLocale();

  const summary = useMemo<SummaryEntry[]>(
    () => [
      { label: "Mutations", value: String(total), detail: "On all branches" },
      { label: "Branches with mutations", value: String(branches.length) },
      { label: "Homoplasic sites", value: String(sites.length), detail: "Sites mutated on several branches" },
      { label: "Substitution model", value: settingText(run, "model", locale) },
      { label: "Reconstruction", value: settingText(run, "method_anc", locale) },
      runTimeEntry(run),
    ],
    [branches.length, locale, run, sites.length, total],
  );

  return (
    <div className="grid gap-4">
      <SummaryStrip entries={summary} />
      {tree === undefined ? <MissingTree /> : <TreeView data={tree} colorBy={undefined} />}
      <div className="grid gap-4 @4xl:grid-cols-[minmax(0,2fr)_minmax(0,1fr)]">
        <Panel title="Branches with the most mutations">
          <DataTable
            label="Branches with the most mutations"
            columns={BRANCH_COLUMNS}
            rows={branches}
            rowId={branchKey}
            initialSorting={COUNT_SORT}
          />
        </Panel>
        <Panel title="Sites mutated on several branches">
          <DataTable
            label="Sites mutated on several branches"
            columns={SITE_COLUMNS}
            rows={sites}
            rowId={siteKey}
            initialSorting={BRANCHES_SORT}
          />
        </Panel>
      </div>
    </div>
  );
}

function branchKey(row: BranchMutations): string {
  return row.name;
}

function siteKey(row: RecurrentSite): string {
  return String(row.position);
}
