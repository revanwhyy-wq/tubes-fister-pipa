# Gambar 7: Perubahan dP kasus acuan akibat variasi parameter +-20%
set terminal pngcairo size 800,500 enhanced font "Arial,12"
set output "output/gambar7_sensitivitas.png"

set xrange [-25:35]
set yrange [-0.6:3.6]
set xtics -20, 10, 30
set ytics ("Massa jenis udara {/Symbol r}_G" 0, "Diameter pipa D" 1, "Viskositas air {/Symbol m}_L" 2, "Parameter Chisholm C" 3)

set grid xtics lc rgb "#dddddd" lw 0.8
set arrow 1 from 0,-0.6 to 0,3.6 nohead lc rgb "black" lw 1.2 front

set xlabel "Perubahan {/Symbol D}P (%)"
set title "Sensitivitas {/Symbol D}P Kasus Acuan (Variasi Parameter {/Symbol \261}20%)"
set key bottom right box lw 1 opaque spacing 1.2

set style fill solid 0.9 border lc rgb "#333333"

# boxxyerror 6-kolom: (x_center, y_center, x_low, x_high, y_low, y_high)
plot "data/sensitivity.dat" using ($3/2.0):($1-0.17):(($3<0)?$3:0):(($3>0)?$3:0):($1-0.34):($1-0.02) \
         with boxxyerror lc rgb "#1f77b4" title "-20%", \
     "data/sensitivity.dat" using ($4/2.0):($1+0.17):(($4<0)?$4:0):(($4>0)?$4:0):($1+0.02):($1+0.34) \
         with boxxyerror lc rgb "#ff7f0e" title "+20%"
