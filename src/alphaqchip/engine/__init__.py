"""TSGP decision engine: from a request to the resource that should compute it.

request -> problem extraction (profile) -> representation -> routes (one per method and
resource, each with a status, an estimate and the evidence behind it) -> decision -> run.

The vocabulary (representations, resources) is the campaign planner's and is not specific
to qubits; use cases are plugins (``alphaqchip.engine.usecases``). See docs/engine.md.
"""
