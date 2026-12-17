# ---- figures for pool2d.edp (sloping floor) ---------------------------
load "ranges.gp"
pal = "defined (0 '#2b4a8f', 0.28 '#4ca7c9', 0.5 '#f4f1dd', 0.72 '#e8913a', 1 '#8f2b2b')"
sc  = 60.0            # arrow length [m] per (m/s)

# ============ 1. temperature + velocity vectors, four times ============
set term pdfcairo enhanced font "Helvetica,10" size 8in,9in background "white"
set output "pool_cell.pdf"
set multiplot layout 4,1 \
  title "Swimming pool 10 m × (1.0 → 2.2 m): temperature and velocity\n".\
        "wind 3 m/s blowing left to right, clear sky, air 20 °C / 50% RH" font ",12"
set pm3d map interpolate 3,3
set palette @pal
set xlabel "x [m]" offset 0,0.6
set ylabel "z [m]"
set cblabel "T [°C]"
set xrange [-0.15:10.15]; set yrange [-2.35:0.1]
set size ratio 0.225
set format cb "%.2f"
do for [k=1:4] {
  idx = word("1 3 5 7", k)
  clk = word("09:00 12:00 15:00 18:00", k)
  set cbrange [value("cbmin_".idx) : value("cbmax_".idx)]
  vmax = value("vmax_".idx)*1000
  set title clk."    max speed ".sprintf("%.1f", vmax)." mm/s".\
            "    (arrow 0.6 m ⇔ 10 mm/s)" font ",10"
  splot "field_p3_".idx.".dat" u 1:2:3 notitle, \
        "vec_p3_".idx.".dat" every 2 u 1:2:(0):($3*sc):($4*sc):(0) \
           w vectors lc rgb "#111111" lw 0.6 size 0.05,25 filled notitle
}
unset multiplot
unset output

# ============ 2. time series ==========================================
reset
set term pdfcairo enhanced font "Helvetica,11" size 8in,8.5in background "white"
set output "pool_ts.pdf"
set multiplot layout 3,1 title "Swimming pool, 06:00 → 18:00, wind 3 m/s" font ",13"
set xlabel "clock time [h]"; set grid; set xrange [6:18]; set xtics 1
set ylabel "T [°C]"; set key top left font ",9" samplen 1.5
set title "temperature"
plot "ts_p3.dat" u 2:3 w l lw 2 lc rgb "#c0392b" t "surface, shallow end (x=1.5 m)", \
     "" u 2:4 w l lw 2 lc rgb "#2471a3" t "surface, deep end (x=8.5 m)", \
     "" u 2:5 w l lw 2 dt 2 lc rgb "#c0392b" t "floor, shallow end", \
     "" u 2:6 w l lw 2 dt 2 lc rgb "#2471a3" t "floor, deep end", \
     "" u 2:7 w l lw 3 lc rgb "#196f3d" t "volume mean", \
     "" u 2:8 w l lw 2 lc rgb "#7d3c98" t "concrete slab"
set title "surface energy fluxes"
set ylabel "W/m²"; set key top right font ",9" samplen 1.5
plot "ts_p3.dat" u 2:9  w l lw 2 lc rgb "#d68910" t "solar entering the water", \
     "" u 2:10 w l lw 2 lc rgb "#2471a3" t "surface losses (LW + sensible + latent)", \
     0 w l lc "black" lw 0.5 notitle
set title "velocity extrema"
set ylabel "mm/s"; set key top right font ",9" samplen 1.5
plot "ts_p3.dat" u 2:($11*1000) w l lw 2 lc rgb "#196f3d" t "max |u| (wind-driven drift)", \
     "" u 2:($12*1000) w l lw 2 lc rgb "#7d3c98" t "max |w|"
unset multiplot
unset output

# ============ 3. profiles, shallow vs deep end ========================
reset
set term pdfcairo enhanced font "Helvetica,11" size 10in,4.4in background "white"
set output "pool_prof.pdf"
set multiplot layout 1,3 title "Temperature profiles" font ",13"
set ylabel "z [m]"; set grid; set key bottom left font ",8" samplen 1.5
set yrange [-2.3:0]
set xlabel "T [°C]"
set title "absolute T at 13:00"
set xtics 0.05; set format x "%.2f"
plot "prof_p3.dat"  u (abs($1-7)<0.01 ? $3 : 1/0):2 w l lw 2.5         lc rgb "#c0392b" t "shallow end (x=1.5 m)", \
     "prof2_p3.dat" u (abs($1-7)<0.01 ? $3 : 1/0):2 w l lw 2.5 \
        lc rgb "#2471a3" t "deep end (x=8.5 m)"
set xlabel "T(z) − T(0) [K]"
set xtics autofreq; set format x "%g"
set title "shallow end, x = 1.5 m (1.0 m deep)"
plot for [k=1:5] "prof_p3_anom.dat" \
   u (abs($1-(2*k+1))<0.01 ? $3 : 1/0):2 w l lw 2 lc k \
   title sprintf("%02d:00", 7+2*k)
set title "deep end, x = 8.5 m (2.2 m deep)"
plot for [k=1:5] "prof2_p3_anom.dat" \
   u (abs($1-(2*k+1))<0.01 ? $3 : 1/0):2 w l lw 2 lc k \
   title sprintf("%02d:00", 7+2*k)
unset multiplot
unset output
