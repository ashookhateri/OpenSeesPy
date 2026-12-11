# Practical example: modal analysis of a 3-storey shear building
# units: t, kN, m, s
wipe
model basic -ndm 1 -ndf 1

set m {100.0 100.0 80.0}
set k {40000.0 30000.0 20000.0}

node 0 0.0
fix 0 1
for {set i 0} {$i < 3} {incr i} {
    set n [expr $i + 1]
    node $n 0.0
    mass $n [lindex $m $i]
    uniaxialMaterial Elastic $n [lindex $k $i]
    element zeroLength $n $i $n -mat $n -dir 1
}

set lam [eigen -fullGenLapack 3]
set pi [expr 2.0 * asin(1.0)]
for {set j 0} {$j < 3} {incr j} {
    set T [expr 2.0 * $pi / sqrt([lindex $lam $j])]
    puts "Mode [expr $j + 1]: T = [format %.4f $T] s"
}
