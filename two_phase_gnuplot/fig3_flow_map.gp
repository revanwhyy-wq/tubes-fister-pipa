# Gambar 3: Peta pola aliran model Taitel-Dukler pada pipa horizontal D = 25 mm
set terminal pngcairo size 800,600 enhanced font "Arial,12"
set output "output/gambar3_peta_pola_aliran.png"

set logscale xy
set format x "10^{%T}"
set format y "10^{%T}"
set xrange [0.1:30]
set yrange [0.03:1.5]
set zrange [-1:10]
set xtics (0.1, 1, 10)
set ytics (0.1, 1)
set mxtics 10
set mytics 10

set xlabel "j_G (m/s)"
set ylabel "j_L (m/s)"
set title "Peta Pola Aliran Model Taitel-Dukler (D = 25 mm)"

set pm3d map corners2color c1
set palette maxcolors 4
set palette defined (0 "#5B9BD5", 1 "#4DD0E1", 2 "#F5A623", 3 "#5CB85C")
set cbrange [-0.5:3.5]
unset colorbox

set key top right box lw 1 opaque samplen 1.5 spacing 1.15

# Layer 1: wilayah pola aliran (pm3d)
# Layer 2: 24 titik kasus simulasi
# Layer 3: dummy entry untuk legenda 4 pola
splot "data/flow_map_grid.dat" using 1:2:3 with pm3d notitle, \
      "data/flow_map_points.dat" using 1:2:(5) with points pt 7 ps 0.95 lc rgb "black" notitle, \
      NaN with points pt 5 ps 1.8 lc rgb "#5B9BD5" title "SS: Berlapis halus", \
      NaN with points pt 5 ps 1.8 lc rgb "#4DD0E1" title "SW: Berlapis bergelombang", \
      NaN with points pt 5 ps 1.8 lc rgb "#F5A623" title "I: Intermiten", \
      NaN with points pt 5 ps 1.8 lc rgb "#5CB85C" title "A: Annular"
