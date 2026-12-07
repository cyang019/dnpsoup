# Input schema (vendored)

These files are copies of the JSON Schema in
[dnpsoup-python](https://github.com/cyang019/dnpsoup-python/tree/main/schema), where they
are generated from the SDK's models. `dnpsoup_exec` compiles them in and checks every
input against them before simulating; see that repository's `schema/README.md` for what
they accept and the rules they cannot express.

Do not edit them here. To update, regenerate them in dnpsoup-python (`dnpsoup schema
schema/`) and copy the four `*.schema.json` files into this folder. The SDK's CI fails
when the copies at its pinned simulator revision differ from its own. After publishing
the updated simulator revision, update the SDK's CI pin to that revision.
