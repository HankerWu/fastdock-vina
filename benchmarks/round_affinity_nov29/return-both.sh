#!/bin/sh
# Native all-return ablation of the already-built both-input engine.
exec "${FD_PREIMAGE_VINA:?set FD_PREIMAGE_VINA to the verified preimage binary}" --separate_hunt_chain "$@"
