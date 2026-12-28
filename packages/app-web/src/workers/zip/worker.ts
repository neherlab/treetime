import { zipOutputs } from "../../results/archive";
import { connectRpc, type RpcPort } from "../rpc";
import { ZIP_ARGUMENTS, type ZipFunctions, type ZipPageFunctions } from "./protocol";

const scope: RpcPort = self;

const page = connectRpc<ZipPageFunctions, ZipFunctions>(
  scope,
  { zip: async (entries) => zipOutputs(entries) },
  {
    arguments: ZIP_ARGUMENTS,
    eventNames: ["crashed"],
    onProtocolError: (message) => {
      void page.crashed(message);
    },
  },
);
