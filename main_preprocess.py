import argparse
import gzip
import os
import re
from pathlib import Path

# 匹配 contig 的 ID，跳过引号内的内容。
CONTIG_FIELD = re.compile(r'"(?:\\.|[^"\\])*"|(?:^##contig=<|,)ID=([^,>\s]+)')


def add_chrom_prefix(source: Path, output: Path, prefix: str) -> None:
    open_input = gzip.open if source.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open

    with open_input(source, "rt", encoding="utf-8", newline="") as reader:
        with output.open("x", encoding="utf-8", newline="") as writer:
            for line in reader:
                if line.startswith("##contig=<"):
                    for match in CONTIG_FIELD.finditer(line):
                        if match.group(1) is not None:
                            start = match.start(1)
                            line = line[:start] + prefix + line[start:]
                            break
                elif not line.startswith("#") and "\t" in line:
                    line = prefix + line

                writer.write(line)

# if __name__ == "__main__":
#     parser = argparse.ArgumentParser()
#     parser.add_argument("input", type=Path, help="输入 VCF")
#     parser.add_argument("prefix", help="要添加的前缀")
#     parser.add_argument("output", type=Path, help="输出 .vcf 文件")
#     args = parser.parse_args()
#     add_chrom_prefix(args.input, args.output, args.prefix)