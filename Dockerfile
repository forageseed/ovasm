ARG RUST_IMAGE=rust:1-alpine
FROM ${RUST_IMAGE} AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock LICENSE build.rs ./
COPY src/ src/
COPY data/ data/
COPY seeddb/ seeddb/
ENV CARGO_PROFILE_RELEASE_STRIP=symbols
RUN cargo build --locked --release \
    && install -Dm755 target/release/ovasm /image/usr/local/bin/ovasm \
    && install -Dm644 seeddb/full-eukaryota.ovseed /image/usr/local/share/ovasm/seeddb/full-eukaryota.ovseed \
    && install -Dm644 LICENSE /image/usr/local/share/ovasm/LICENSE \
    && install -dm1777 /image/tmp \
    && install -dm755 /image/work \
    && chown 65532:65532 /image/work

FROM scratch
COPY --from=build /image/ /
WORKDIR /work
USER 65532:65532
ENTRYPOINT ["/usr/local/bin/ovasm"]
CMD ["--help"]
