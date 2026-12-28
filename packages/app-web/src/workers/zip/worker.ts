import { zipOutputs } from "../../results/archive";
import { connectRpc, type RpcPort } from "../rpc";
import { ZIP_ARGUMENTS, type ZipFunctions, type ZipPageFunctions } from "./protocol";

const scope: RpcPort = self;

connectRpc<ZipPageFunctions, ZipFunctions>(
  scope,
  { zip: async (entries) => zipOutputs(entries) },
  {
    arguments: ZIP_ARGUMENTS,
    onProtocolError: (message) => {
      console.error(`[TreeTime] ${message}`);
    },
  },
);
