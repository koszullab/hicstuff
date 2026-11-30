# The image of hicstuff (CONVENTIONS.md § 15), which release.yml builds from
# the released wheel (dist/*.whl): it holds what PyPI holds, and the programs
# pip cannot install. Dependabot updates the base.
FROM mambaorg/micromamba:2.10.0

# The aligners, which are not on PyPI, and htslib for bgzip. bwa also runs
# in-process through pybwa, a dependency of hicstuff; samtools is not needed:
# hicstuff runs the samtools that pysam bundles.
RUN micromamba install -y -n base -c conda-forge -c bioconda \
    python=3.13 pip bowtie2 bwa minimap2 htslib \
    && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER dist/*.whl /tmp/dist/
RUN micromamba run -n base pip install --no-cache-dir /tmp/dist/*.whl \
    && rm -rf /tmp/dist

WORKDIR /home/mambauser
# micromamba's: it activates the environment, then runs the command given
# (docker run IMAGE hicstuff …), or bash.
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh"]
