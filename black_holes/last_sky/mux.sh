#!/usr/bin/env bash
set -euo pipefail
ffmpeg -loglevel error -y -i silent.mp4 -i score.wav -map 0:v:0 -map 1:a:0 -c:v copy -c:a aac -b:a 256k -af volume=-5dB -movflags +faststart -metadata title="The Last Sky" -metadata comment="Solar Render. Simulated free fall through a Schwarzschild horizon. Synthetic galaxy. Original electronic score." The-Last-Sky.mp4
