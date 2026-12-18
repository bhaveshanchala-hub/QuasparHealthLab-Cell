"""Helios hosted workspace: a separate production entry point around the tested local engine.

Nothing here ships in the desktop package. The engine modules under ``src/`` are imported unchanged; this
package adds identity, tenancy, storage, the contribution workflow and the operations around them.
"""
VERSION = "0.1.0-beta"
