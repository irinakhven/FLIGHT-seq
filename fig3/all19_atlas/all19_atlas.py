"""Compatibility entry point for the earlier all19 event workflow."""

from flight_atlas.events import (
    AC_EXCLUSION, ATLAS, CATALOGUE, HERE, LABELS, MARKERS, POOL, RESULTS,
    RGC, RGC_ANCHORS, RGC_SUPPORT, annotation_audit, assignment_counts, event_models,
    load_metadata, main, pseudobulk, quantify_events, read_models, run,
)


if __name__ == "__main__":
    main()
