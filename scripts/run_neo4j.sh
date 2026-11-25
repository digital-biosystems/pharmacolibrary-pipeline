#!/usr/bin/env bash
#
# run_neo4j.sh — start the evidence graph's local Neo4j (Docker) if it is not running, and
# report its state.
#
#   scripts/run_neo4j.sh            # check, start if needed, report
#   scripts/run_neo4j.sh --status   # check and report only; never starts or creates anything
#
# Checks: docker, the password file, the pipeline's graph URI, the container and its volume.
#   container running        -> report
#   container stopped        -> docker start, wait for Bolt, report
#   no container, volume     -> create the container on the existing volume (data kept)
#   no container, no volume  -> create both; a password file is generated if there is none
# Report: image, ports, memory settings, store size, Neo4j version, nodes/relationships,
# drugs per loader version, chunks with a vector, the vector index.
#
# The password never appears on a command line (it is handed to docker through the
# environment). Memory settings apply only when the container is created: an existing
# container keeps its own; the report says when they are below NEO4J_HEAP / NEO4J_PAGECACHE.
#
# Env overrides:
#   NEO4J_CONTAINER   container name     (default pharmacolibrary-neo4j)
#   NEO4J_VOLUME      data volume        (default pharmacolibrary-neo4j-data)
#   NEO4J_IMAGE       image              (default neo4j:2026.04-community)
#   NEO4J_BOLT_PORT   host Bolt port     (default 7688; 127.0.0.1 only)
#   NEO4J_HTTP_PORT   host browser port  (default 7475; 127.0.0.1 only)
#   NEO4J_HEAP        heap max           (default 4G)
#   NEO4J_PAGECACHE   page cache         (default 8G)
#   NEO4J_WAIT        seconds to wait for Bolt after a start (default 300)
#   PK_GRAPH_PASSWORD_FILE  password file (default ~/.config/pharmacolibrary/neo4j_password)

set -uo pipefail
REPO_ROOT="$(git -C "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")" rev-parse --show-toplevel)"
NAME="${NEO4J_CONTAINER:-pharmacolibrary-neo4j}"
VOLUME="${NEO4J_VOLUME:-pharmacolibrary-neo4j-data}"
IMAGE="${NEO4J_IMAGE:-neo4j:2026.04-community}"
BOLT_PORT="${NEO4J_BOLT_PORT:-7688}"
HTTP_PORT="${NEO4J_HTTP_PORT:-7475}"
HEAP="${NEO4J_HEAP:-4G}"
PAGECACHE="${NEO4J_PAGECACHE:-8G}"
WAIT="${NEO4J_WAIT:-300}"
PASSWORD_FILE="${PK_GRAPH_PASSWORD_FILE:-$HOME/.config/pharmacolibrary/neo4j_password}"
LOCAL_JSON="$REPO_ROOT/pharmacolibrary.local.json"
STATUS_ONLY=0
[[ "${1:-}" == "--status" ]] && STATUS_ONLY=1

ok()   { echo "  ok    $*"; }
warn() { echo "  WARN  $*"; }
fail() { echo "  FAIL  $*" >&2; exit 1; }

echo "== checks"
command -v docker >/dev/null || fail "docker not found"
docker info >/dev/null 2>&1 || fail "docker daemon not reachable (is it running? is $USER in the docker group?)"
ok "docker"

volume_exists=0
docker volume inspect "$VOLUME" >/dev/null 2>&1 && volume_exists=1
# a missing container makes docker inspect print an empty line and fail: test the status itself
state="$(docker inspect "$NAME" --format '{{.State.Status}}' 2>/dev/null)"; state="${state:-missing}"

if [[ -f "$PASSWORD_FILE" ]]; then
  mode="$(stat -c %a "$PASSWORD_FILE")"
  [[ "$mode" == 600 ]] && ok "password file $PASSWORD_FILE" \
    || warn "password file $PASSWORD_FILE has mode $mode — run: chmod 600 $PASSWORD_FILE"
elif [[ "$state" == missing && $volume_exists == 0 && $STATUS_ONLY == 0 ]]; then
  (umask 077; mkdir -p "$(dirname "$PASSWORD_FILE")"; openssl rand -hex 20 > "$PASSWORD_FILE")   # hex: NEO4J_AUTH rejects a '/' in the password
  ok "password file $PASSWORD_FILE generated (new database)"
else
  fail "no password file $PASSWORD_FILE — the existing database's password is needed there (mode 600)"
fi
PW="$(tr -d '\n' < "$PASSWORD_FILE")"

uri="${PK_GRAPH_URI:-}"
if [[ -z "$uri" && -f "$LOCAL_JSON" ]]; then
  uri="$(python3 -c 'import json,sys; print((json.load(open(sys.argv[1])).get("graph") or {}).get("uri",""))' "$LOCAL_JSON" 2>/dev/null)"
fi
if [[ -z "$uri" ]]; then
  warn "no graph URI: the pipeline will not sync. Add to $LOCAL_JSON: \"graph\": {\"uri\": \"bolt://localhost:$BOLT_PORT\"}"
elif [[ "$uri" != *":$BOLT_PORT"* ]]; then
  warn "graph URI $uri does not point at port $BOLT_PORT"
else
  ok "graph URI $uri"
fi
(( volume_exists )) && ok "volume $VOLUME" || echo "  --    volume $VOLUME does not exist yet"
echo "  --    container $NAME: $state"

cypher() {   # password through the environment, not the command line
  NEO4J_USERNAME=neo4j NEO4J_PASSWORD="$PW" docker exec -e NEO4J_USERNAME -e NEO4J_PASSWORD \
    "$NAME" cypher-shell --format plain "$1" 2>/dev/null
}
wait_bolt() {
  local t=0 st
  until cypher "RETURN 1" >/dev/null; do
    st="$(docker inspect "$NAME" --format '{{.State.Status}} {{.RestartCount}}')"
    if [[ "$st" == exited* || ( "$st" == restarting* ) || "${st#* }" -gt 0 ]]; then
      echo "  last log lines (password masked):"
      docker logs --tail 5 "$NAME" 2>&1 | while IFS= read -r l; do echo "    ${l//"$PW"/***}"; done
      fail "$NAME is crash-looping ($st) — see: docker logs $NAME"
    fi
    (( t >= WAIT )) && fail "no Bolt answer after ${WAIT}s — see: docker logs --tail 50 $NAME"
    sleep 5; t=$((t + 5))
  done
  ok "Bolt answers after ${t}s"
}

if (( STATUS_ONLY == 0 )); then
  case "$state" in
    running) ;;
    missing)
      if docker ps --format '{{.Names}} {{.Ports}}' | grep -q "127.0.0.1:$BOLT_PORT->\|0.0.0.0:$BOLT_PORT->"; then
        fail "port $BOLT_PORT is taken by another container: $(docker ps --format '{{.Names}} {{.Ports}}' | grep ":$BOLT_PORT->" | cut -d' ' -f1)"
      fi
      echo "== creating $NAME ($IMAGE) on volume $VOLUME$( (( volume_exists )) && echo ' (existing data)')"
      NEO4J_AUTH="neo4j/$PW" docker run -d --name "$NAME" --restart unless-stopped \
        -p "127.0.0.1:$BOLT_PORT:7687" -p "127.0.0.1:$HTTP_PORT:7474" \
        -v "$VOLUME:/data" -e NEO4J_AUTH \
        -e NEO4J_server_memory_heap_initial__size=1G -e NEO4J_server_memory_heap_max__size="$HEAP" \
        -e NEO4J_server_memory_pagecache_size="$PAGECACHE" \
        -e NEO4J_db_tx__log_rotation_retention__policy="1G size" \
        "$IMAGE" >/dev/null || fail "docker run failed"
      wait_bolt ;;
    *)
      echo "== starting $NAME (was $state)"
      docker start "$NAME" >/dev/null || fail "docker start failed — see: docker logs --tail 50 $NAME"
      wait_bolt ;;
  esac
  state="$(docker inspect "$NAME" --format '{{.State.Status}}')"
fi

echo "== status"
if [[ "$state" != running ]]; then
  echo "  $NAME is $state$( (( STATUS_ONLY )) && echo ' — run without --status to start it')"
  exit 1
fi
docker inspect "$NAME" --format \
  '  container  {{.Name}}  image {{.Config.Image}}  up since {{.State.StartedAt}}  restart={{.HostConfig.RestartPolicy.Name}}' \
  | sed 's#  container  /#  container  #'
echo "  bolt       bolt://localhost:$BOLT_PORT   browser http://localhost:$HTTP_PORT"
envs="$(docker inspect "$NAME" --format '{{range .Config.Env}}{{println .}}{{end}}')"
heap="$(sed -n 's/^NEO4J_server_memory_heap_max__size=//p' <<<"$envs")"
cache="$(sed -n 's/^NEO4J_server_memory_pagecache_size=//p' <<<"$envs")"
echo "  memory     heap ${heap:-default}, page cache ${cache:-default}"
to_mb() { numfmt --from=iec "${1^^}" 2>/dev/null | awk '{print int($1/1048576)}'; }
if [[ -n "$heap" && -n "$cache" ]] && \
   (( $(to_mb "$heap") < $(to_mb "$HEAP") || $(to_mb "$cache") < $(to_mb "$PAGECACHE") )); then
  warn "below the recommended heap $HEAP / page cache $PAGECACHE; settings apply at creation — stop syncs and" \
       "embedding runs, then: docker rm -f $NAME && scripts/run_neo4j.sh (the volume keeps the data)"
fi
docker exec "$NAME" sh -c 'du -sh /data/databases/neo4j /data/transactions/neo4j 2>/dev/null' \
  | awk '{printf "  store      %s %s\n", $1, $2}'

cypher "RETURN 1" >/dev/null || { warn "Bolt does not answer yet (starting?) — re-run in a minute"; exit 1; }
q() { cypher "$1" | tail -n +2; }
echo "  neo4j      $(q 'CALL dbms.components() YIELD name, versions, edition WHERE name = "Neo4j Kernel" RETURN versions[0] + " " + edition' | tr -d '"')"
echo "  graph      $(q 'MATCH (n) RETURN count(n)') nodes, $(q 'MATCH ()-[r]->() RETURN count(r)') relationships"
show() { local v; v="$(cat)"; echo "${v:-none}"; }
echo "  drugs      $(q 'MATCH (d:Drug) WITH d.graph_loader_version AS v, count(*) AS n ORDER BY v RETURN collect("loader v" + coalesce(toString(v), "?") + ": " + toString(n))' | tr -d '[]"' | show)"
# embed_model is written with each vector: counting it reads no 2560-d vector (75 s vs 3 s)
echo "  chunks     $(q 'MATCH (c:Chunk) RETURN toString(count(c.embed_model)) + " of " + toString(count(*)) + " with a vector"' | tr -d '"')"
echo "  vectors    $(q 'SHOW VECTOR INDEXES YIELD name, state, populationPercent, options RETURN name + " " + state + " " + toString(populationPercent) + "% dim " + toString(options.indexConfig["vector.dimensions"])' | tr -d '"' | tr '\n' ' ' | show)"
