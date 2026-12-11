# Practical example: simply supported beam under uniform load
# units: kN, m
wipe
model basic -ndm 2 -ndf 3

set L 6.0
set n 10
set E 200.0e6
set A 0.01
set I 8.0e-5
set w 20.0

for {set i 0} {$i <= $n} {incr i} {
    node [expr $i + 1] [expr $i * $L / $n] 0.0
}
fix 1 1 1 0
fix [expr $n + 1] 0 1 0

geomTransf Linear 1
for {set i 1} {$i <= $n} {incr i} {
    element elasticBeamColumn $i $i [expr $i + 1] $A $E $I 1
}

timeSeries Linear 1
pattern Plain 1 1 {
    for {set i 1} {$i <= $n} {incr i} {
        eleLoad -ele $i -type -beamUniform [expr -$w]
    }
}

system BandGeneral
numberer RCM
constraints Plain
integrator LoadControl 1.0
algorithm Linear
analysis Static
analyze 1

set mid [expr $n / 2 + 1]
puts "OpenSees midspan deflection (m): [nodeDisp $mid 2]"
