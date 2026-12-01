# DRUMMER at a pinned commit, layered on the frozen conda environment from Step 7
# (built on Seqera Containers from modules/local/drummer/environment.yml).
# DRUMMER is GPL-3.0: its code is downloaded here at image build time, never copied into this repository.
FROM community.wave.seqera.io/library/bedtools_pysam_samtools_biopython_pruned:5e758d1b71cc5aeb

ARG DRUMMER_COMMIT=6683822c6210083e4ab0eecb4b6327e3c55f4c46

RUN git init -q /opt/drummer \
    && git -C /opt/drummer fetch -q --depth 1 https://github.com/DepledgeLab/DRUMMER.git "${DRUMMER_COMMIT}" \
    && git -C /opt/drummer checkout -q FETCH_HEAD \
    && rm -rf /opt/drummer/.git \
    && chmod -R a+rX /opt/drummer \
    && test -f /opt/drummer/DRUMMER.py

# modules/local/drummer/main.nf uses this instead of fetching DRUMMER at run time
ENV DRUMMER_HOME=/opt/drummer

LABEL org.opencontainers.image.source="https://github.com/bhargava-morampalli/rnamodbench" \
    org.opencontainers.image.description="DRUMMER (DepledgeLab/DRUMMER@6683822) for rnamodbench" \
    org.opencontainers.image.licenses="GPL-3.0-only"
