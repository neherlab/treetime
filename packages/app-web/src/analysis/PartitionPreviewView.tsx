import type {
  AlignmentPartitions,
  CheckFix,
  PartitionFacts,
  PartitionPreview,
  SiteCoverage,
} from "@neherlab/app-contracts";
import { Button } from "@neherlab/design/ui/button";
import { Table, TableBody, TableCell, TableHead, TableHeader, TableRow } from "@neherlab/design/ui/table";
import { cn } from "cn";
import { useCallback, useContext, useId, useMemo } from "react";
import { useFormContext } from "react-hook-form";

import { toFormValue, type FormConfig } from "./formValues";
import {
  itemError,
  itemPartitions,
  lanePatterns,
  laneRects,
  partitionColor,
  patternId,
  PartitionViewContext,
} from "./partitionView";

const LANE_HEIGHT = 6;

export function PartitionPreviewView({ number, whole }: { number: number; whole: boolean }) {
  const { preview, fresh, failed } = useContext(PartitionViewContext);
  const item = itemPartitions(preview, number);
  const error = itemError(preview, number);

  if (preview === undefined || (item === undefined && error === undefined && preview.unavailable === undefined)) {
    return null;
  }

  return (
    <div aria-busy={!fresh && !failed} className={cn("grid gap-2 border-t pt-2", !fresh && "opacity-60")}>
      {!fresh && (
        <span className="text-muted-foreground text-xs">
          {failed ? "The partitions are not checked" : "Checking the partitions..."}
        </span>
      )}
      {preview.unavailable !== undefined && (
        <span className="text-muted-foreground text-xs">{preview.unavailable}</span>
      )}
      {error !== undefined && (
        <div className="grid gap-1">
          <span className="text-destructive text-xs">{error.message}</span>
          {error.fix !== undefined && <FixButton fix={error.fix} disabled={!fresh} />}
        </div>
      )}
      {item !== undefined &&
        item.partitions.length > 0 &&
        (whole ? <WholeLine item={item} /> : <ItemView item={item} preview={preview} />)}
      {number === 1 && preview.warnings.length > 0 && (
        <ul aria-label="Partition warnings" className="grid gap-0.5">
          {preview.warnings.map((warning) => (
            <li key={warning.message} className="text-warning text-xs">
              {warning.message}
            </li>
          ))}
        </ul>
      )}
    </div>
  );
}

function WholeLine({ item }: { item: AlignmentPartitions }) {
  const [partition] = item.partitions;

  return partition === undefined ? null : (
    <span className="text-muted-foreground text-xs">
      Partition {partition.name}: {sitesText(partition)}
    </span>
  );
}

function ItemView({ item, preview }: { item: AlignmentPartitions; preview: PartitionPreview }) {
  return (
    <>
      {item.coverage !== undefined && <CoverageBar coverage={item.coverage} />}
      <SiteMap item={item} />
      <Table aria-label="Partitions">
        <TableHeader>
          <TableRow>
            <TableHead>Partition</TableHead>
            <TableHead>Rule</TableHead>
            <TableHead>CDSs</TableHead>
            <TableHead>Codon positions</TableHead>
            <TableHead className="text-right">Sites</TableHead>
            <TableHead>Share group</TableHead>
          </TableRow>
        </TableHeader>
        <TableBody>
          {item.partitions.map((partition) => (
            <PartitionRow key={partition.number} partition={partition} preview={preview} />
          ))}
        </TableBody>
      </Table>
    </>
  );
}

function PartitionRow({ partition, preview }: { partition: PartitionFacts; preview: PartitionPreview }) {
  const group = preview.share_groups.find((candidate) => candidate.number === partition.share_group);

  return (
    <TableRow>
      <TableCell className="font-mono text-xs">
        <span className="flex items-center gap-1.5">
          <Swatch number={partition.number} />
          {partition.name}
        </span>
      </TableCell>
      <TableCell className="text-xs tabular-nums">{partition.rule ?? "automatic"}</TableCell>
      <TableCell className="max-w-56 truncate font-mono text-xs" title={partition.cds.join(", ")}>
        {partition.cds.join(", ")}
      </TableCell>
      <TableCell className="font-mono text-xs">{partition.codon_positions?.join("+") ?? ""}</TableCell>
      <TableCell className="text-right text-xs tabular-nums">{sitesText(partition)}</TableCell>
      <TableCell className="text-xs" title={group?.reason}>
        {group === undefined ? "" : `${group.number}: ${group.params.join(", ")}`}
      </TableCell>
    </TableRow>
  );
}

function Swatch({ number }: { number: number }) {
  return (
    <svg aria-hidden viewBox="0 0 8 8" className="size-2 shrink-0">
      <rect width="8" height="8" rx="1" fill={partitionColor(number - 1)} />
    </svg>
  );
}

function SiteMap({ item }: { item: AlignmentPartitions }) {
  const height = item.partitions.length * LANE_HEIGHT;
  const id = `site-map-${useId().replaceAll(/[^\w-]/gu, "")}`;

  return (
    <figure
      aria-label={`Sites of the ${item.partitions.length} partitions along the alignment of ${item.length} sites`}
      className="m-0"
    >
      <svg
        aria-hidden
        viewBox={`0 0 ${item.length} ${height}`}
        preserveAspectRatio="none"
        className="bg-muted max-h-48 w-full rounded-sm"
        height={height * 2}
      >
        {item.partitions.map((partition, lane) => (
          <SiteLane key={partition.number} map={id} partition={partition} lane={lane} height={height} />
        ))}
      </svg>
    </figure>
  );
}

function SiteLane({
  map,
  partition,
  lane,
  height,
}: {
  map: string;
  partition: PartitionFacts;
  lane: number;
  height: number;
}) {
  const color = partitionColor(partition.number - 1);
  const rects = useMemo(() => laneRects(partition), [partition]);
  const patterns = useMemo(() => lanePatterns(rects), [rects]);

  return (
    <g fill={color}>
      <title>{partition.name}</title>
      <defs>
        {patterns.map((pattern) => (
          <pattern
            key={pattern.id}
            id={`${map}-${lane}-${pattern.id}`}
            patternUnits="userSpaceOnUse"
            x={pattern.phase}
            width={pattern.step}
            height={height}
          >
            <rect width={1} height={height} />
          </pattern>
        ))}
      </defs>
      {rects.map((rect) => (
        <rect
          key={rect.x}
          x={rect.x}
          y={lane * LANE_HEIGHT + 1}
          width={rect.width}
          height={LANE_HEIGHT - 2}
          fill={rect.step > 1 ? `url(#${map}-${lane}-${patternId(rect)})` : undefined}
        />
      ))}
    </g>
  );
}

function CoverageBar({ coverage }: { coverage: SiteCoverage }) {
  const total = coverage.coding + coverage.noncoding;
  const coding = total === 0 ? 0 : (coverage.coding / total) * 100;

  return (
    <div className="grid gap-1">
      <svg aria-hidden viewBox="0 0 100 4" preserveAspectRatio="none" className="h-1.5 w-full rounded-sm">
        <rect width="100" height="4" fill="var(--data-gray)" />
        <rect width={coding} height="4" fill="var(--data-blue)" />
      </svg>
      <span className="text-muted-foreground text-xs tabular-nums">
        {coverage.coding.toLocaleString("en-US")} coding sites, {coverage.noncoding.toLocaleString("en-US")} non-coding
        sites
      </span>
    </div>
  );
}

function FixButton({ fix, disabled }: { fix: CheckFix; disabled: boolean }) {
  const { setValue } = useFormContext<FormConfig>();

  const apply = useCallback(() => {
    for (const setting of fix.patch) {
      setValue(setting.key, toFormValue(setting.value), { shouldDirty: true, shouldValidate: true });
    }
  }, [fix, setValue]);

  return (
    <Button
      type="button"
      variant="outline"
      size="sm"
      disabled={disabled}
      onClick={apply}
      className="justify-self-start"
    >
      {fix.label}
    </Button>
  );
}

function sitesText(partition: PartitionFacts): string {
  const sites = partition.sites.toLocaleString("en-US");

  return partition.variable_sites === undefined
    ? `${sites} sites`
    : `${sites} sites, ${partition.variable_sites.toLocaleString("en-US")} variable`;
}
