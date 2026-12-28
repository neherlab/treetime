export function filesForSetting<T>(files: readonly T[], list: boolean): T[] {
  return list ? [...files] : files.slice(0, 1);
}
