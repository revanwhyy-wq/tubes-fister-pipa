# Gambar 6: Konvergensi taksiran rata-rata dP dan f_pk terhadap durasi rekaman
set terminal pngcairo size 800,560 enhanced font "Arial,12"
set output "output/gambar6_konvergensi.png"

set logscale xyy2
set format x "10^{%T}"
set format y "10^{%T}"
set format y2 "10^{%T}"

set xrange [4:200]
set yrange [0.003:1]
set y2range [0.01:1]
set xtics (10, 100)
set mxtics 10
set ytics nomirror (0.01, 0.1, 1) textcolor rgb "#1f77b4"
set y2tics (0.01, 0.1, 1) textcolor rgb "#d62728"
set mytics 10
set my2tics 10

set xlabel "Durasi rekaman (s)"
set ylabel "Simpangan baku {/Symbol D}P (%)" textcolor rgb "#1f77b4"
set y2label "Simpangan baku f_{pk} (Hz)" textcolor rgb "#d62728"
set title "Konvergensi Terhadap Durasi Rekaman (j_L = 0,4, j_G = 3,0 m/s)"

set grid xtics ytics lc rgb "#dddddd" lw 0.8

set key top right box lw 1 opaque spacing 1.2

plot "data/convergence.dat" using 1:2 axes x1y1 with linespoints lc rgb "#1f77b4" lw 2 pt 7 ps 1.2 title "{/Symbol D}P", \
     "data/convergence.dat" using 1:3 axes x1y2 with linespoints lc rgb "#d62728" lw 2 dt 2 pt 5 ps 1.2 title "f_{pk}"
