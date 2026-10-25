# OpenAPI schema fixture

`openapi-3.1-schema.json` is the unmodified OpenAPI Initiative structural schema fetched on 2026-10-25 from:

https://spec.openapis.org/oas/3.1/schema/2025-09-15

SHA-256: `d0a3955182364c7b5fdebfd0583ecad259a870b4a2fe86a1b0fe8785f8224fed` (33,126 bytes).

Source project: https://github.com/OAI/OpenAPI-Specification

The project's Apache 2.0 license is preserved in `OPENAPI-LICENSE.txt`, fetched from its `main/LICENSE`. The fixture itself is hash-pinned in the test. It validates OpenAPI 3.1 structure, deliberately excluding Schema Object validation; tests additionally validate and compile each generated JSON Schema 2020-12 component. No runtime/test network fetching is enabled in the validator.
