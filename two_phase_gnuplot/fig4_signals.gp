# Gambar 4: Contoh sinyal tekanan diferensial sintetis (20 s) untuk empat pola aliran
set terminal pngcairo size 850,920 enhanced font "Arial,11"
set output "output/gambar4_sinyal_sintetis.png"

set multiplot layout 4,1 margins 0.11, 0.96, 0.07, 0.95 spacing 0.06

set xrange [0:20]
set grid xtics ytics lc rgb "#e0e0e0" lw 0.6
set ylabel "{/Symbol D}P (Pa)"
unset key

# Panel 1: SS
set format x ""
unset xlabel
set title "SS (j_L = 0,05, j_G = 0,5 m/s)" offset 0,-0.5
plot "data/signals_20s.dat" using 1:2 with lines lc rgb "#1f77b4" lw 1.0

# Panel 2: SW
set title "SW (j_L = 0,05, j_G = 8,0 m/s)" offset 0,-0.5
plot "data/signals_20s.dat" using 1:3 with lines lc rgb "#1f77b4" lw 1.0

# Panel 3: I
set title "I (j_L = 0,4, j_G = 3,0 m/s)" offset 0,-0.5
plot "data/signals_20s.dat" using 1:4 with lines lc rgb "#1f77b4" lw 1.0

# Panel 4: A
set format x "%g"
set xlabel "t (s)"
set title "A (j_L = 0,15, j_G = 8,0 m/s)" offset 0,-0.5
plot "data/signals_20s.dat" using 1:5 with lines lc rgb "#1f77b4" lw 1.0

unset multiplot
