# Gambar 2: Penurunan tekanan dua fase terhadap kecepatan superfisial udara
set terminal pngcairo size 800,600 enhanced font "Arial,12" lw 1.5
set output "output/gambar2_penurunan_tekanan.png"

set logscale xy
set format x "10^{%T}"
set format y "10^{%T}"
set xrange [0.15:25]
set yrange [4:12000]
set xtics (1, 10)
set ytics (10, 100, 1000, 10000)
set mxtics 10
set mytics 10
set grid xtics ytics lc rgb "#cccccc" lw 0.8, mxtics mytics lc rgb "#eeeeee" lw 0.5

set xlabel "j_G (m/s)"
set ylabel "{/Symbol D}P (L = 1 m) (Pa)"
set title "Penurunan Tekanan Dua Fase (Lockhart-Martinelli / Chisholm)"

set key top left box lw 1 opaque spacing 1.2

plot "data/dp_curves.dat" using 1:2 with linespoints lc rgb "#1f77b4" lw 2 pt 5 ps 1.2 title "j_L = 0,05 m/s", \
     "data/dp_curves.dat" using 1:3 with linespoints lc rgb "#ff7f0e" lw 2 pt 7 ps 1.2 title "j_L = 0,15 m/s", \
     "data/dp_curves.dat" using 1:4 with linespoints lc rgb "#2ca02c" lw 2 pt 9 ps 1.3 title "j_L = 0,4 m/s", \
     "data/dp_curves.dat" using 1:5 with linespoints lc rgb "#d62728" lw 2 pt 13 ps 1.3 title "j_L = 1,0 m/s"
