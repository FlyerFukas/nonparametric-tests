"""Python projelerinden parametrikolmayan paketini çağırma (inst/cli.R JSON köprüsü).

Kullanım:  py ornekler/python_kopru.py
Rscript yolu ortam değişkeni RSCRIPT ile değiştirilebilir.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

RSCRIPT = os.environ.get("RSCRIPT", r"C:\Program Files\R\R-4.5.2\bin\Rscript.exe")
CLI = Path(__file__).resolve().parent.parent / "inst" / "cli.R"


def npar(islem: str, **argumanlar) -> dict:
    """cli.R'a JSON gönderir, sonuç sözlüğünü döndürür; R tarafı hata verirse RuntimeError.

    Vektörler liste; gruplar sözlük {"A": [...], "B": [...]}; blok verisi satır satır liste [[...], [...]].
    """
    girdi = {"islem": islem, "argumanlar": argumanlar}
    sonuc = subprocess.run([RSCRIPT, str(CLI), "-"], input=json.dumps(girdi, ensure_ascii=False).encode("utf-8"),
                           capture_output=True, timeout=120)
    cikti = json.loads(sonuc.stdout.decode("utf-8"))
    if sonuc.returncode != 0 or "hata" in cikti:
        raise RuntimeError(cikti.get("hata", sonuc.stderr.decode("utf-8", "replace")))
    return cikti


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    # Uydurma: iki sayfa sürümünde oturum süresi (saniye), çarpık dağılım.
    mw = npar("mann_whitney", x=[48, 52, 61, 39, 75, 58, 44, 230, 66, 51], y=[41, 38, 45, 36, 50, 47, 33, 42, 120, 39])
    print("U:", mw["deger"], "p:", round(mw["p"], 4))
    print(mw["yorum"])
    # Uydurma: üç kanaldan gelen müşterilerin memnuniyet puanı (1-10).
    kw = npar("kruskal_wallis", gruplar={"web": [7, 8, 6, 9, 7], "magaza": [5, 6, 4, 6, 5, 7], "telefon": [8, 9, 9, 7]})
    print(kw["yorum"])
