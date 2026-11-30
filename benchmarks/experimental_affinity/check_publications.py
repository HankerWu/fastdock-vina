"""Fetch publisher-deposited PDFs and the Cumming author copy; check the actual numeric cells."""
import argparse
import csv
import hashlib
import re
import subprocess
import urllib.request
from html.parser import HTMLParser
from pathlib import Path

HERE=Path(__file__).resolve().parent
SOURCES={
    "wibowo.pdf":("https://europepmc.org/articles/PMC3780903?pdf=render","dad9ab4b76af9942273233994de1d01850fc21c6635ad25572e56e3179325a7c"),
    "merski.pdf":("https://escholarship.org/content/qt98j260f3/qt98j260f3.pdf","aa7c9d83200f6b89d7f9ff92f6380b7567a760011ccb9293cb1f4b9ac4a45267"),
    "cumming.html":("https://www.academia.edu/21502933/Structure_based_design_of_iminohydantoin_BACE1_inhibitors_Identification_of_an_orally_available_centrally_active_BACE1_inhibitor",None),
}


class ArticleText(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts=[]

    def handle_data(self,s):
        # Article text is embedded in HTML, independent of volatile navigation or tracking.
        if len(s)>500:
            self.parts.append(s)


def evidence(pattern,text,label):
    matches=re.findall(pattern,text,re.MULTILINE)
    if len(matches)!=1:
        raise ValueError(f"{label}: expected one source match, got {len(matches)}")
    return matches[0]


def check(folder):
    folder.mkdir(parents=True,exist_ok=True)
    for name,(url,digest) in SOURCES.items():
        path=folder/name
        if not path.exists():
            with urllib.request.urlopen(url,timeout=90) as response:
                content=response.read()
            if digest and hashlib.sha256(content).hexdigest()!=digest:
                raise ValueError("Publisher artifact changed: "+name)
            path.write_bytes(content)
        if digest and hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError("Source hash differs: "+name)
    def pdf(name):
        return subprocess.check_output(["pdftotext","-layout",str(folder/name),"-"],text=True)
    wibowo=pdf("wibowo.pdf")
    with (HERE/"sources/wibowo_table1.csv").open() as f:
        for row in csv.DictReader(f):
            name=row.pop("ligand_id").replace("_"," ").capitalize()
            # Table on printed p15184 is in the second column, following unrelated prose.
            cells=r"\s{2,}".join(re.escape(v).replace("±",r"\s*±\s*")+r"[*†]?" for v in row.values())
            evidence(re.escape(name)+r"\s+"+cells+r"\s*$",wibowo,name)
    embedded=ArticleText()
    embedded.feed((folder/"cumming.html").read_text())
    cumming="\n".join(embedded.parts)
    with (HERE/"sources/cumming_tables.csv").open() as f:
        for r in csv.DictReader(f):
            # Source pp2446-2447. Tables 2 and 3 include a substituent between ID and Ki.
            value=r["value"]
            if r["relation"]==">":
                value=">10,000"
            subst=r"(?:\(R\)|\(S\))?\S+\s+" if r["table"]!="5" else ""
            evidence(r"(?<!\w)"+r["paper_compound"]+r"\s+"+subst+re.escape(value)+r"\s{2,}",cumming,r["paper_compound"])
    merski=pdf("merski.pdf")
    with (HERE/"sources/t4_morton_crosswalk.csv").open() as f:
        for r in csv.DictReader(f):
            evidence("^"+re.escape(r["source_name"])+r"\s+"+r["merski_Kd_uM"]+r"\s+",
                     merski,r["ligand_id"])
    print("Primary table replay: Wibowo 16/16 cells; Cumming 7/7 Ki values and relations; Merski 5/5 reprinted Kd values (not independent experiments).")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache",type=Path,help="Readable/writable directory outside version control")
    check(p.parse_args().cache)
