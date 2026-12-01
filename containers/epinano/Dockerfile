# EpiNano at a pinned commit, layered on the frozen conda environment from Step 7
# (built on Seqera Containers from modules/local/epinano_error/environment.yml).
# EpiNano is GPL-2.0: its code is downloaded here at image build time, never copied into this repository.
FROM community.wave.seqera.io/library/pysam_samtools_git_numpy_pruned:7b3d397ed3473f51

ARG EPINANO_COMMIT=eba4700953cc6e6e0ad0a4f846e7e071c43fe51c

RUN git init -q /opt/epinano \
    && git -C /opt/epinano fetch -q --depth 1 https://github.com/novoalab/EpiNano.git "${EPINANO_COMMIT}" \
    && git -C /opt/epinano checkout -q FETCH_HEAD \
    && rm -rf /opt/epinano/.git \
    && chmod -R a+rX /opt/epinano \
    && test -f /opt/epinano/Epinano_Variants.py

# modules/local/epinano_error/main.nf uses this instead of fetching EpiNano at run time
ENV EPINANO_HOME=/opt/epinano

LABEL org.opencontainers.image.source="https://github.com/bhargava-morampalli/rnamodbench" \
    org.opencontainers.image.description="EpiNano (novoalab/EpiNano@eba4700) for rnamodbench" \
    org.opencontainers.image.licenses="GPL-2.0-only"
