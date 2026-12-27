#!/usr/bin/env bash
set -e
cd "$(dirname "$(realpath "$0")")"
if [[ -x "$PWD/tools/java/bin/java" ]]; then export JAVA_HOME="$PWD/tools/java"; export PATH="$JAVA_HOME/bin:$PATH"; fi
export PATH="$PWD/tools/ad4/usr/bin:$PWD/tools/p2rank_2.5.1:$PATH"
exec bash ./start.sh
