#!/usr/bin/env bash
# scripts/ops/neo4j-to-kb.sh — move the evidence graph's Neo4j store from its Docker volume to
# <knowledgebase>/graphdb/neo4j/, i.e. onto the KB's (external) storage. Same image, ports and
# password; the old container is kept stopped as pharmacolibrary-neo4j-volume and its volume is
# not touched, so a rollback is: docker rm -f pharmacolibrary-neo4j &&
# docker rename pharmacolibrary-neo4j-volume pharmacolibrary-neo4j && docker start pharmacolibrary-neo4j
#
#   scripts/ops/neo4j-to-kb.sh            # dry run: what would happen
#   scripts/ops/neo4j-to-kb.sh --apply    # stop, copy, start the new container
#
# The new container runs as the invoking user (the KB drive may be ntfs3 mounted with a fixed
# uid, where chown to Neo4j's own uid is impossible), with a larger heap and page cache for the
# whole-KB graph, and keeps transaction logs to 1 GB (the default keeps two days' worth: a full
# sync writes the whole graph into them). Stop graph syncs and agent runs that sync first.
set -euo pipefail
REPO="$(git -C "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")" rev-parse --show-toplevel)"
NAME="${NEO4J_CONTAINER:-pharmacolibrary-neo4j}"
VOLUME="${NEO4J_VOLUME:-pharmacolibrary-neo4j-data}"
IMAGE="$(docker inspect "$NAME" --format '{{.Config.Image}}')"
DEST="$(readlink -f "$REPO/knowledgebase")/graphdb/neo4j"
PASSWORD_FILE="${PK_GRAPH_PASSWORD_FILE:-$HOME/.config/pharmacolibrary/neo4j_password}"
echo "container $NAME ($IMAGE), volume $VOLUME -> $DEST"
if [[ "${1:-}" != "--apply" ]]; then
  echo "dry run; --apply to: stop $NAME, copy $VOLUME to $DEST/data, rename $NAME to" \
       "$NAME-volume, start $NAME on 127.0.0.1:7688/7475 with $DEST"
  exit 0
fi
[[ -e "$DEST/data/databases" ]] && { echo "$DEST/data already holds a store; not overwriting"; exit 1; }
mkdir -p "$DEST/data" "$DEST/logs"
docker stop "$NAME" >/dev/null
docker run --rm --entrypoint sh -v "$VOLUME:/from:ro" --mount "type=bind,src=$DEST/data,dst=/to" \
  "$IMAGE" -c 'cp -r /from/. /to/'
docker rename "$NAME" "$NAME-volume"
docker update --restart no "$NAME-volume" >/dev/null
docker run -d --name "$NAME" --restart unless-stopped --user "$(id -u):$(id -g)" \
  -p 127.0.0.1:7688:7687 -p 127.0.0.1:7475:7474 \
  --mount "type=bind,src=$DEST/data,dst=/data" --mount "type=bind,src=$DEST/logs,dst=/logs" \
  -e NEO4J_AUTH="neo4j/$(tr -d '\n' < "$PASSWORD_FILE")" \
  -e NEO4J_server_memory_heap_initial__size=1G -e NEO4J_server_memory_heap_max__size=4G \
  -e NEO4J_server_memory_pagecache_size=4G \
  -e NEO4J_db_tx__log_rotation_retention__policy="1G size" \
  "$IMAGE" >/dev/null
for _ in $(seq 60); do
  docker exec "$NAME" cypher-shell -u neo4j -p "$(tr -d '\n' < "$PASSWORD_FILE")" \
    "MATCH (n) RETURN count(n) AS nodes" 2>/dev/null && { echo "moved: $DEST"; exit 0; }
  sleep 5
done
echo "the new container did not answer within 5 minutes: docker logs $NAME"; exit 1
