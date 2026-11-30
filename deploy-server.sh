#!/usr/bin/env bash
# 레포(origin/main)와 서버(/srv/tutor)를 똑같이 맞춘다.
#
#  - 푸시된 상태(HEAD == origin/main, 작업 트리 깨끗)일 때만 실행한다.
#  - verify_*.py 가 전부 통과해야 서버를 건드린다.
#  - 적용 전에 서버 전체를 ~/tutor-backup-*.tar.gz 로 백업한다 (최근 10개 유지).
#  - 서버에만 있는 파일은 지우지 않는다 (--delete 없음).
#  - 레포의 *.html 과 katex/ 만 반영한다 (README, verify, AGENTS 등은 서버에 올리지 않음).
#
# 사용: ./deploy-server.sh          (푸시 직후 항상 실행)
#       TUTOR_SRV=/경로 TUTOR_URL=https://주소 ./deploy-server.sh
set -euo pipefail

SRV="${TUTOR_SRV:-/srv/tutor}"
URL="${TUTOR_URL:-https://lab.junuaryclaw.page}"
cd "$(dirname "$0")"
say(){ printf '\n== %s ==\n' "$*"; }

say "1) 레포 상태 확인"
[ -z "$(git status --porcelain)" ] || { echo "중단: 작업 트리가 깨끗하지 않음 — 커밋·푸시 후 실행"; exit 1; }
git fetch -q origin main
[ "$(git rev-parse HEAD)" = "$(git rev-parse origin/main)" ] || { echo "중단: HEAD 가 origin/main 과 다름 — 푸시(또는 pull) 후 실행"; exit 1; }
echo "HEAD = origin/main = $(git rev-parse --short HEAD)"

say "2) 검증 스크립트"
for f in verify_*.py; do python3 "$f" >/dev/null 2>&1 || { echo "중단: $f 실패"; exit 1; }; done
echo "verify_*.py $(ls verify_*.py | wc -l)개 전부 통과"

say "3) 백업"
B="$HOME/tutor-backup-$(date +%Y%m%d-%H%M%S).tar.gz"
tar czf "$B" -C "$(dirname "$SRV")" "$(basename "$SRV")"
echo "$B ($(du -h "$B" | cut -f1))"
ls -1t "$HOME"/tutor-backup-*.tar.gz | tail -n +11 | xargs -r rm -f --

INC=(--include='*.html' --include='katex/***' --exclude='*')

say "4) 변경 예정 (체크섬 비교)"
rsync -rcni --itemize-changes "${INC[@]}" ./ "$SRV/" | grep -v -E '^\.d|^\.f ' || echo "(변경 없음)"

say "5) 적용"
sudo rsync -rc --chown=root:root --chmod=F664,D755 "${INC[@]}" ./ "$SRV/"
sudo chmod 664 "$SRV"/*.html "$SRV"/katex/NOTICE.txt

say "6) 서버 파일 = 레포 파일 (바이트 비교)"
bad=0
for f in *.html $(find katex -type f); do cmp -s "$f" "$SRV/$f" || { echo "DIFF $f"; bad=1; }; done
[ "$bad" = 0 ] || { echo "실패: 서버 파일이 레포와 다름"; exit 1; }
echo "HTML $(ls *.html | wc -l)개 + katex $(find katex -type f | wc -l)개 일치"

say "7) 라이브 주소 확인 ($URL)"
bad=0
for f in *.html; do
  a=$(curl -fsS --max-time 20 "$URL/$f" | sha256sum | cut -c1-16) || a=ERR
  b=$(sha256sum "$f" | cut -c1-16)
  [ "$a" = "$b" ] || { echo "DIFF(live) $f"; bad=1; }
done
for u in "" katex/katex.min.js; do
  code=$(curl -s -o /dev/null -w '%{http_code}' --max-time 20 "$URL/$u"); [ "$code" = 200 ] || { echo "HTTP $code /$u"; bad=1; }
done
[ "$bad" = 0 ] || { echo "실패: 라이브 주소가 레포와 다름"; exit 2; }
echo "라이브 $(ls *.html | wc -l)개 해시 일치, HTTP 200"
echo; echo "서버 동기화 완료 ($(git rev-parse --short HEAD))"
