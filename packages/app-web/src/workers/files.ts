export const RUN_FOLDER = "/run";

export const INPUT_FOLDER = `${RUN_FOLDER}/inputs`;

const OUTPUT_FOLDERS = "/outputs";

const READ_BLOCK_BYTES = 1024 * 1024;

export function withMounted<T>(module: ModuleFiles, mounts: readonly Mount[], call: () => T): T {
  const unmount = mountAll(module, mounts);

  try {
    return call();
  } finally {
    unmount();
  }
}

export function mountAll(module: ModuleFiles, mounts: readonly Mount[]): () => void {
  const mounted: string[] = [];
  const unmount = (): void => {
    mounted.toReversed().forEach((folder) => {
      module.FS.unmount(folder);
      module.FS.rmdir(folder);
    });
  };

  try {
    mounts.forEach(({ folder, files }) => {
      module.FS.mkdirTree(folder);
      module.FS.mount(module.WORKERFS, { blobs: files.map(({ name, blob }) => ({ name, data: blob })) }, folder);
      mounted.push(folder);
    });
  } catch (error) {
    unmount();

    throw error;
  }

  return unmount;
}

export function inputMount(files: readonly NamedBlob[]): Mount {
  return { folder: INPUT_FOLDER, files };
}

export function outputMount(index: number, files: readonly NamedBlob[]): Mount {
  return { folder: `${OUTPUT_FOLDERS}/${String(index)}`, files };
}

export function takeOutput(module: ModuleFiles, path: string): Blob {
  const file = `${RUN_FOLDER}/${path}`;
  const stream = module.FS.open(file, "r");
  const parts: Uint8Array<ArrayBuffer>[] = [];

  try {
    for (;;) {
      const block = new Uint8Array(READ_BLOCK_BYTES);
      const read = module.FS.read(stream, block, 0, READ_BLOCK_BYTES);

      if (read === 0) {
        break;
      }

      parts.push(read === READ_BLOCK_BYTES ? block : block.slice(0, read));
    }
  } finally {
    module.FS.close(stream);
  }

  module.FS.unlink(file);

  return new Blob(parts);
}

export interface NamedBlob {
  name: string;
  blob: Blob;
}

export interface Mount {
  folder: string;
  files: readonly NamedBlob[];
}

export interface ModuleFiles {
  FS: {
    mkdirTree(path: string): void;
    mount(type: ModuleFiles["WORKERFS"], options: { blobs: Array<{ name: string; data: Blob }> }, folder: string): void;
    unmount(folder: string): void;
    rmdir(folder: string): void;
    open(path: string, flags: string): FileStream;
    read(stream: FileStream, buffer: Uint8Array, offset: number, length: number): number;
    close(stream: FileStream): void;
    unlink(path: string): void;
  };
  WORKERFS: FileSystemType;
}

interface FileStream {
  readonly fd: number;
}

interface FileSystemType {
  mount(mount: never): unknown;
}
