import { zSparseConfig, zWebCommand } from "@neherlab/app-contracts";
import * as z from "zod";

export const draftFileSchema = z.strictObject({
  name: z.string(),
  data: z.string().optional(),
});

export const draftSourceSchema = z.strictObject({
  label: z.string(),
  origin: z.enum(["dataset", "file", "config"]),
  size: z.number().int().nonnegative().optional(),
  files: z.array(draftFileSchema),
});

export const draftSchema = z.strictObject({
  command: zWebCommand,
  config: zSparseConfig,
  sources: z.record(z.string(), draftSourceSchema),
  view: z.enum(["main", "all"]),
  search: z.string(),
  changed_only: z.boolean(),
  code_format: z.enum(["cli", "yaml"]),
});

export const preferencesSchema = z.strictObject({
  sidebar_width: z.number().positive().optional(),
  show_web_build_memory_warning: z.boolean().optional(),
});

export type DraftFile = z.infer<typeof draftFileSchema>;

export type DraftSource = z.infer<typeof draftSourceSchema>;

export type DraftOrigin = DraftSource["origin"];

export type Draft = z.infer<typeof draftSchema>;

export type DraftView = Draft["view"];

export type CodeFormat = Draft["code_format"];

export type Preferences = z.infer<typeof preferencesSchema>;
