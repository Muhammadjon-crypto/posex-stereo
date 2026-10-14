#!/bin/bash
# p2rank 2.3 needs Java <= 17 (its Groovy rejects class major 65 from Java 21), and its
# launcher script breaks on the JAVA_TOOL_OPTIONS this environment exports.
exec env -u JAVA_TOOL_OPTIONS JAVA_HOME=/home/claude/jdk17 \
     PATH=/home/claude/jdk17/bin:$PATH bash /home/claude/p2rank/prank "$@"
