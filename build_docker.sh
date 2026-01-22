#!/bin/bash
NAMESPACE="${1:-codebase_b380_app}"
docker build -t "$NAMESPACE" .