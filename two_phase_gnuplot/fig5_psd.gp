# Gambar 5: Rapat spektrum daya Welch ternormalisasi terhadap kuadrat rata-rata
set terminal pngcairo size 800,600 enhanced font "Arial,12"
set output "output/gambar5_psd_welch.png"

set logscale xy
set format x "10^{%T}"
set format y "10^{%T}"
set xrange [0.04:100]
set yrange [1e-10:1]

set grid xtics ytics lc rgb "#dddddd" lw 0.8
set xlabel "f (Hz)"
set ylabel "PSD ternormalisasi (1/Hz)"
set title "Rapat Spektrum Daya Welch Ternormalisasi"

set xtics (0.1, 1, 10, 100)
set ytics (1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1)
set mxtics 10
set mytics 10

set key bottom center horizontal box lw 1 opaque samplen 2.2 width 1.5

plot "data/psd_welch.dat" using 1:2 with lines lc rgb "#1f77b4" lw 1.5 title "SS", \
     "data/psd_welch.dat" using 1:3 with lines lc rgb "#ff7f0e" lw 1.5 title "SW", \
     "data/psd_welch.dat" using 1:4 with lines lc rgb "#2ca02c" lw 1.5 title "I", \
     "data/psd_welch.dat" using 1:5 with lines lc rgb "#d62728" lw 1.5 title "A"
