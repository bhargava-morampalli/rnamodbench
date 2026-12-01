# yanocomp (fork of bartongroup/yanocomp, MIT) at a pinned commit, layered on the frozen conda environment
# from Step 7 (built on Seqera Containers from modules/local/yanocomp_prepare/environment.yml without its pip line).
FROM community.wave.seqera.io/library/click_click-log_git_h5py_pruned:66ab4a5de19a7c51

ARG YANOCOMP_COMMIT=a9ae9656ddea9fa02573e4e35c8746f1f3b2dabf

# --no-deps: every dependency is already in the conda environment, and pip must not replace conda packages
RUN pip install --no-cache-dir --no-deps "git+https://github.com/bhargava-morampalli/yanocomp.git@${YANOCOMP_COMMIT}" \
    && pip check \
    && yanocomp --help > /dev/null

LABEL org.opencontainers.image.source="https://github.com/bhargava-morampalli/rnamodbench" \
    org.opencontainers.image.description="yanocomp (bhargava-morampalli/yanocomp@a9ae965) for rnamodbench" \
    org.opencontainers.image.licenses="MIT"
