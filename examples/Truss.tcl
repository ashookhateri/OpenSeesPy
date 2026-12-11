# units: kip, in
# Basic Truss Example - OpenSees Wiki (opensees.berkeley.edu)
wipe
model BasicBuilder -ndm 2 -ndf 2

# nodes: node nodeId xCrd yCrd
node 1   0.0  0.0
node 2 144.0  0.0
node 3 168.0  0.0
node 4  72.0 96.0

# boundary conditions
fix 1 1 1
fix 2 1 1
fix 3 1 1

# material and elements
uniaxialMaterial Elastic 1 3000
element Truss 1 1 4 10.0 1
element Truss 2 2 4 5.0 1
element Truss 3 3 4 5.0 1

# loads
timeSeries Linear 1
pattern Plain 1 1 {
    load 4 100 -50
}

# analysis
system BandSPD
numberer RCM
constraints Plain
integrator LoadControl 1.0
algorithm Linear
analysis Static

# output
recorder Node -file example.out -time -node 4 -dof 1 2 disp
recorder Element -file eleGlobal.out -time -ele 1 2 3 forces
recorder Element -file eleLocal.out -time -ele 1 2 3 basicForces

analyze 1
puts "node 4 displacement: [nodeDisp 4]"
