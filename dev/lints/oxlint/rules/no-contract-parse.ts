import { defineRule } from "@oxlint/plugins";

import { bindingImport } from "./binding.ts";
import { contractsPackage, isContractsSource } from "./contracts.ts";

const PARSE_METHODS = new Set(["parse", "safeParse", "parseAsync", "safeParseAsync"]);

export const noContractParseRule = defineRule({
  meta: {
    type: "problem",
    docs: {
      description:
        "Disallow parsing with a generated schema outside the trust boundaries; data that the same build produces already has its generated type.",
    },
    messages: {
      contractParse:
        "`{{schema}}.{{method}}()` parses data that already has its generated type. Use the typed value; parse only where untrusted data enters the app.",
    },
    schema: [
      {
        type: "object",
        properties: { package: { type: "string" } },
        required: ["package"],
        additionalProperties: false,
      },
    ],
  },
  createOnce(context) {
    return {
      CallExpression(node) {
        const { callee } = node;

        if (
          callee.type !== "MemberExpression" ||
          callee.computed ||
          callee.property.type !== "Identifier" ||
          !PARSE_METHODS.has(callee.property.name) ||
          callee.object.type !== "Identifier"
        ) {
          return;
        }

        const contracts = contractsPackage(context.options);
        const binding = bindingImport(callee.object, context.sourceCode);

        if (binding !== undefined && contracts !== undefined && isContractsSource(binding.source, contracts)) {
          context.report({
            node,
            messageId: "contractParse",
            data: { schema: callee.object.name, method: callee.property.name },
          });
        }
      },
    };
  },
});
