#!/usr/bin/env bash
# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

set -euo pipefail

helper="$1"
tmp_dir="$(mktemp -d "${TMPDIR:-/tmp}/kepler-sec-regress-test.XXXXXX")"
trap 'rm -rf "${tmp_dir}"' EXIT

# Copy the helper so its output directory also stays inside the temporary tree.
mkdir -p "${tmp_dir}/repo/regress" "${tmp_dir}/case"
cp "${helper}" "${tmp_dir}/repo/regress/run_sec_strategies_regress.sh"
printf 'verification: sec\n' > "${tmp_dir}/case/config.yaml"

cat > "${tmp_dir}/fake-kepler-formal" <<'EOF'
#!/usr/bin/env bash
echo "SEC partially proved equivalence at k = 1: 1/2 outputs proved; remaining outputs are inconclusive."
exit 1
EOF
chmod +x "${tmp_dir}/fake-kepler-formal"

cat > "${tmp_dir}/fake-equivalent-kepler-formal" <<'EOF'
#!/usr/bin/env bash
echo "No difference was found. SEC proved equivalence at k = 1."
exit 0
EOF
chmod +x "${tmp_dir}/fake-equivalent-kepler-formal"

cat > "${tmp_dir}/fake-inconclusive-kepler-formal" <<'EOF'
#!/usr/bin/env bash
echo "SEC was inconclusive up to max_k = 1: no proof or counterexample"
exit 2
EOF
chmod +x "${tmp_dir}/fake-inconclusive-kepler-formal"

cat > "${tmp_dir}/fake-different-kepler-formal" <<'EOF'
#!/usr/bin/env bash
echo "Difference was found. SEC found a counterexample at k = 1."
exit 3
EOF
chmod +x "${tmp_dir}/fake-different-kepler-formal"

for expectation in expect-equivalent-or-partial allow-inconclusive allow-unset-state-inconclusive; do
  bash "${tmp_dir}/repo/regress/run_sec_strategies_regress.sh" \
    "partial-${expectation}" \
    "${tmp_dir}/case" \
    "${tmp_dir}/fake-kepler-formal" \
    config.yaml \
    "${expectation}" \
    engine=pdr
done

bash "${tmp_dir}/repo/regress/run_sec_strategies_regress.sh" \
  equivalent-positive \
  "${tmp_dir}/case" \
  "${tmp_dir}/fake-equivalent-kepler-formal" \
  config.yaml \
  expect-equivalent-or-partial \
  engine=pdr

bash "${tmp_dir}/repo/regress/run_sec_strategies_regress.sh" \
  inconclusive-measurement \
  "${tmp_dir}/case" \
  "${tmp_dir}/fake-inconclusive-kepler-formal" \
  config.yaml \
  allow-inconclusive \
  engine=pdr

bash "${tmp_dir}/repo/regress/run_sec_strategies_regress.sh" \
  different-negative \
  "${tmp_dir}/case" \
  "${tmp_dir}/fake-different-kepler-formal" \
  config.yaml \
  expect-different \
  engine=pdr

# An edited copy may end with a difference or with outputs that are not proved,
# and never with a proof.
for verdict in different partial equivalent; do
  case "${verdict}" in
    partial) binary=fake-kepler-formal ;;
    *) binary="fake-${verdict}-kepler-formal" ;;
  esac
  accepted=yes
  bash "${tmp_dir}/repo/regress/run_sec_strategies_regress.sh" \
    "edited-${verdict}" \
    "${tmp_dir}/case" \
    "${tmp_dir}/${binary}" \
    config.yaml \
    expect-different-or-partial \
    engine=pdr || accepted=no
  if [[ "${verdict}" == equivalent && "${accepted}" == yes ]] ||
      [[ "${verdict}" != equivalent && "${accepted}" == no ]]; then
    echo "Wrong answer for an edited copy that ends as ${verdict}" >&2
    exit 1
  fi
done

if bash "${tmp_dir}/repo/regress/run_sec_strategies_regress.sh" \
    inconclusive-positive \
    "${tmp_dir}/case" \
    "${tmp_dir}/fake-inconclusive-kepler-formal" \
    config.yaml \
    expect-equivalent-or-partial \
    engine=pdr; then
  echo "Positive equivalence unexpectedly accepted an inconclusive result" >&2
  exit 1
fi

# Strict equivalence remains available for regressions that require a full
# proof; it must continue to reject the distinct partial-proof exit code.
if bash "${tmp_dir}/repo/regress/run_sec_strategies_regress.sh" \
    partial-strict \
    "${tmp_dir}/case" \
    "${tmp_dir}/fake-kepler-formal" \
    config.yaml \
    expect-equivalent \
    engine=pdr; then
  echo "Strict equivalence unexpectedly accepted a partial proof" >&2
  exit 1
fi

# Every CLI verdict must retain its own nonnegative, finite decimal runtime,
# including runs rejected by the helper's expectation checks above.
for test_name in \
    partial-expect-equivalent-or-partial \
    partial-allow-inconclusive \
    partial-allow-unset-state-inconclusive \
    equivalent-positive \
    inconclusive-measurement \
    different-negative \
    inconclusive-positive \
    partial-strict; do
  seconds_file="${tmp_dir}/repo/regress-output/${test_name}/sec/pdr.seconds"
  if [[ ! -s "${seconds_file}" ]]; then
    echo "Missing CLI runtime for ${test_name}" >&2
    exit 1
  fi
  seconds="$(< "${seconds_file}")"
  if [[ ! "${seconds}" =~ ^[0-9]+\.[0-9]+$ ]]; then
    echo "Invalid CLI runtime for ${test_name}: ${seconds}" >&2
    exit 1
  fi
done
