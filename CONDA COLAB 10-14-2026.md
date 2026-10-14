Pada 10/14/2026 terjadi perubahan enviroment google colab sehingga instalisasi conda colab 
Notebook mengalami ketidakcocokan antara environment Python, CondaColab, Pixi, dan dependensi yang dibutuhkan untuk simulasi protein–ligan.

Instalisasi conda colab dari ipynb original ganti kode "Install conda colab" dengan kode berikut:

```r
#@title **Install Conda Colab**
#@markdown It will restart the kernel (session), don't worry.

!pip install -q condacolab
import condacolab
condacolab.install()
```

Bila tertulis "✨🍰✨ Everything looks OK!" lanjutkan "Install dependencies"
