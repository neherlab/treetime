#!/usr/bin/env bash
#
# Shell helpers shared by the scripts in dev/. Portable to bash 3.2 and to the
# BSD userland of macOS.

# Export the KEY=VALUE lines of a dotenv file with the values that `just`
# (dotenvy) reads from the same file, so the justfile and the scripts that run
# without it agree: an `export ` prefix, spaces around `=`, single quotes
# (literal), double quotes and unquoted values with backslash escapes and
# substitution of ${NAME} and $NAME (letters and digits only, as in dotenvy)
# from the environment and the lines before, and a trailing ` # comment`. A
# variable that is already set in the environment wins over the file. A line
# that just rejects stops with an error that names the file and the line; values
# over several lines are not supported. The file is parsed, never executed.
load_env_file() {
  local file="${1:?}" line number=0 key value
  [[ -r "${file}" ]] || return 0
  while IFS= read -r line || [[ -n "${line}" ]]; do
    number=$((number + 1))
    line="${line%$'\r'}"
    line="${line#"${line%%[![:space:]]*}"}"
    line="${line%"${line##*[![:space:]]}"}"
    [[ -z "${line}" || "${line}" == \#* ]] && continue
    if [[ ! "${line}" =~ ^(export[[:space:]]+)?([A-Za-z_][A-Za-z0-9_.]*)[[:space:]]*=[[:space:]]*(.*)$ ]]; then
      printf '%s, line %d: expected NAME=VALUE: %s\n' "${file}" "${number}" "${line}" >&2
      return 1
    fi
    key="${BASH_REMATCH[2]}"
    value="${BASH_REMATCH[3]}"
    if [[ "${value}" == \#* ]]; then
      value=""
    elif ! value="$(env_file_value "${value}")"; then
      printf '%s, line %d: malformed value of %s: %s\n' "${file}" "${number}" "${key}" "${BASH_REMATCH[3]}" >&2
      return 1
    fi
    # A key with a dot is valid in dotenv files and cannot be a shell variable.
    [[ "${key}" == *.* ]] && continue
    if [[ -z "${!key+x}" ]]; then
      export "${key}=${value}"
    fi
  done <"${file}"
}

# Print the value part of a dotenv line as dotenvy parses it (see
# load_env_file); fail on a value that dotenvy rejects.
env_file_value() {
  local input="${1}" output="" name="" substitution="" quote="" escaped="" at_end="" char index
  for ((index = 0; index < ${#input}; index++)); do
    char="${input:index:1}"
    if [[ -n "${at_end}" ]]; then
      case "${char}" in
      " " | $'\t') ;;
      "#") break ;;
      *) return 1 ;;
      esac
    elif [[ -n "${escaped}" ]]; then
      case "${char}" in
      \\ | \' | \" | \$ | " ") output+="${char}" ;;
      n) output+=$'\n' ;;
      *) return 1 ;;
      esac
      escaped=""
    elif [[ "${quote}" == "'" ]]; then
      if [[ "${char}" == "'" ]]; then quote=""; else output+="${char}"; fi
    elif [[ -n "${substitution}" ]]; then
      if [[ "${char}" == [[:alnum:]] ]]; then
        name+="${char}"
      elif [[ "${substitution}" == braced ]]; then
        if [[ "${char}" == "}" ]]; then
          output+="$(env_file_variable "${name}")"
          name="" substitution=""
        else
          name+="${char}"
        fi
      elif [[ "${char}" == "{" && -z "${name}" ]]; then
        substitution=braced
      else
        output+="$(env_file_variable "${name}")"
        name=""
        if [[ "${char}" == "\$" ]]; then
          substitution=plain
        else
          substitution=""
          output+="${char}"
        fi
      fi
    elif [[ "${char}" == "\$" ]]; then
      substitution=plain
    elif [[ "${quote}" == '"' ]]; then
      case "${char}" in
      \") quote="" ;;
      \\) escaped=1 ;;
      *) output+="${char}" ;;
      esac
    else
      case "${char}" in
      \' | \") quote="${char}" ;;
      \\) escaped=1 ;;
      " " | $'\t') at_end=1 ;;
      *) output+="${char}" ;;
      esac
    fi
  done
  [[ "${substitution}" != braced && -z "${quote}" ]] || return 1
  output+="$(env_file_variable "${name}")"
  printf '%s' "${output}"
}

# Print the value of an environment variable for a dotenv substitution; an
# unset variable or a name that no variable can have gives nothing.
env_file_variable() {
  if [[ "${1}" =~ ^[A-Za-z_][A-Za-z0-9_]*$ ]]; then
    printf '%s' "${!1-}"
  fi
}

# Run a command under an exclusive lock of the project's Bun cache
# (BUN_INSTALL_CACHE_DIR, which dev/docker/run sets), so two installs of the
# worktrees never fill one cache at the same time. Container installs copy
# packages; host installs keep the backend and cache of the user.
with_bun_cache_lock() {
  if [[ -n "${TREETIME_CONTAINER:-}" && -n "${BUN_INSTALL_CACHE_DIR:-}" ]]; then
    flock "${BUN_INSTALL_CACHE_DIR}/.install.lock" "$@" --backend=copyfile
  else
    "$@"
  fi
}

# Print a short content hash of files and directories (recursively), their
# relative paths included, plus any extra literal strings given after them.
hash_files() {
  local sha
  if command -v sha256sum >/dev/null 2>&1; then
    sha=(sha256sum)
  else
    sha=(shasum -a 256)
  fi
  local arg
  {
    for arg in "$@"; do
      if [[ -d "${arg}" ]]; then
        find "${arg}" -type f | LC_ALL=C sort | while IFS= read -r file; do
          "${sha[@]}" "${file}"
        done
      elif [[ -f "${arg}" ]]; then
        "${sha[@]}" "${arg}"
      else
        printf '%s\n' "${arg}"
      fi
    done
  } | "${sha[@]}" | cut -c1-16
}

# Print the CPU budget of the containers of dev/docker/run: TREETIME_DOCKER_CPUS,
# default 8, lowered to the CPU count of the Docker daemon, because `docker run
# --cpus` rejects a value above it.
docker_cpu_budget() {
  local budget="${TREETIME_DOCKER_CPUS:-8}" available
  if ! [[ "${budget}" =~ ^[0-9]+([.][0-9]+)?$ ]] || ! awk -v b="${budget}" 'BEGIN { exit !(b > 0) }'; then
    printf 'TREETIME_DOCKER_CPUS must be a positive number of CPUs, got: %s\n' "${budget}" >&2
    return 1
  fi
  available="$(docker info --format '{{.NCPU}}' 2>/dev/null)" || available=""
  awk -v b="${budget}" -v a="${available}" 'BEGIN { if (a > 0 && b > a) b = a; print b }'
}

# Print the share of a CPU budget for one of several containers that run at the
# same time, with two decimals and at least the 0.01 CPUs that Docker accepts.
docker_cpu_share() {
  awk -v b="${1:?}" -v n="${2:?}" 'BEGIN { c = b / n; if (c < 0.01) c = 0.01; printf "%.2f\n", c }'
}

# Build a Docker image with `docker buildx build` and the given arguments. Print
# nothing when the build succeeds; when it fails, print the context and the
# whole build log to stderr (run_quiet). With BUILDKIT_PROGRESS set, stream the
# build to stderr in that progress mode instead, to watch a long build.
docker_build_quiet() {
  local context="${1:?context}"
  shift
  if [[ -n "${BUILDKIT_PROGRESS:-}" ]]; then
    docker buildx build "$@" >&2
  else
    run_quiet "${context}" docker buildx build --progress=plain "$@"
  fi
}

# Run a command with its output held back, and print nothing when it succeeds.
# When it fails, or a signal stops it, print the context and the whole output
# of the command to stderr. Return the exit status of the command, or 128 plus
# the signal number. The command reads no standard input.
run_quiet() (
  local context="${1:?context}" log pid status=0
  shift
  log="$(mktemp)"
  trap 'rm -f "${log}"' EXIT
  trap 'stop_quiet "${!:-}" "${context}" "${log}" INT; exit 130' INT
  trap 'stop_quiet "${!:-}" "${context}" "${log}" TERM; exit 143' TERM
  "$@" </dev/null >"${log}" 2>&1 &
  pid="$!"
  wait "${pid}" || status=$?
  if ((status != 0)); then
    print_failed_log "${context} (exit ${status})" "${log}"
  fi
  exit "${status}"
)

# Stop the command of run_quiet after a signal, then print its output so far.
stop_quiet() {
  local pid="${1}" context="${2}" log="${3}" signal="${4}"
  if [[ -n "${pid}" ]]; then
    kill "${pid}" 2>/dev/null || true # the command may have ended already
    wait "${pid}" || true             # the status is that of the signal
  fi
  print_failed_log "${context} (stopped by SIG${signal})" "${log}"
}

# Print a context line and then a log file to stderr, ending with a newline.
print_failed_log() {
  printf '%s:\n' "${1}" >&2
  cat "${2}" >&2
  if [[ -n "$(tail -c 1 "${2}")" ]]; then
    printf '\n' >&2
  fi
}
