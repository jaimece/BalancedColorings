#=
Test some of the functionalities in BalancedColoringsLite.jl
using some well known examples from the literature on coupled cell networks

Let's assume Oscar is not available.
Without Oscar we cannot identify symmetry group of network or of patterns 

Jaime Cisternas,Santiago, December 2025
=#

if ~("./" in LOAD_PATH)
    push!(LOAD_PATH,"./")
end

using Revise
using Combinatorics
using LinearAlgebra
using BalancedColoringsLite
const BC = BalancedColoringsLite

#####

# Stewart, Golubitsky, Pivato - 2003 - Symmetry groupoids and patterns of synchrony in coupled cell networks.pdf
# Pivato network, also known as bowtie
# directed, regular, nonsymmetric

label = "pivato"
println("\n$(label)\n")

# builds adjacency matrix, uses A[source,target]
ND = 5
A = zeros(Int64,ND,ND);
A[1,4] = 1
A[1,5] = 1
A[2,1] = 1
A[2,5] = 1
A[3,2] = 1
A[4,3] = 1
A[5,1] = 1
A[5,2] = 1
A[5,3] = 1
A[5,4] = 1

sumA = sum(A,dims=1)
@assert allequal(sumA)

xy = [(1,1), (-1,1), (-1,-1), (1,-1), (0,0)]

allelments = permutations(1:ND)
elments = BC.findsymmetries(A,allelments)
Nelments = length(elments)

sumA = sum(A,dims=2)

minsyncpattern = BC.findminimalpattern(A)

syncpatternsk = BC.findallpatterns(A,true)
Nsync = length(syncpatternsk)

println("Some examples")
@show p = syncpatternsk[3]
@show R,L = BC.projectionmatrices(p)

# generate state in polydiagonal space
@show x = L*randn(length(p))

# measures distance to polydiagonal space
@show norm(x - L*R*x)

syncpatterns = BC.createdictionary(A,syncpatternsk,elments)

C, Cnonred = BC.compareall(syncpatterns,syncpatternsk);

#@assert false

# Finds classes of conjugate patterns
classes, classesk, invclasses = BC.findclasses(syncpatterns,syncpatternsk,elments)
Nclass = length(classes)
println("Number of sync patterns : $(Nsync), number of classes : $(Nclass)")

BC.plot_network(label,A,xy)

BC.plot_patterns(label,A,xy,syncpatterns,syncpatternsk,classes,classesk)

CC,ER = BC.latticeclasses(Cnonred,syncpatterns,syncpatternsk,classes,classesk,invclasses)

BC.plot_lattice(label,CC,ER,syncpatterns,classesk)

#####

# Golubitsky, Nicol, Stewart - 2004 - Some Curious Phenomena in Coupled Cell Networks.pdf
# Ring of 6 nodes with next-nearest neighbors
# undirected, regular, symmetric

label = "nicol"
println("\n$(label)\n")

# builds adjacency matrix, uses A[source,target]
ND = 6
NN = 2
A = zeros(Int64,ND,ND);
for i in 1:ND
    for j in 1:ND
        if (min(abs(i-j+ND),abs(i-j-ND),abs(i-j))<=NN) & (i!=j)
            A[i,j] = 1
        end
    end
end

sumA = sum(A,dims=1)
@assert allequal(sumA)

xy = [(cos(2*pi*t/ND),sin(2*pi*t/ND)) for t in 0:(ND-1)]

allelments = permutations(1:ND)
elments = BC.findsymmetries(A,allelments)
Nelments = length(elments)

sumA = sum(A,dims=2)

minsyncpattern = BC.findminimalpattern(A,true)

syncpatternsk = BC.findallpatterns(A,true)
Nsync = length(syncpatternsk)

syncpatterns = BC.createdictionary(A,syncpatternsk,elments)

C, Cnonred = BC.compareall(syncpatterns,syncpatternsk);

# Finds classes of conjugate patterns
classes, classesk, invclasses = BC.findclasses(syncpatterns,syncpatternsk,elments)
Nclass = length(classes)
println("Number of sync patterns : $(Nsync), number of classes : $(Nclass)")

BC.plot_network(label,A,xy)

BC.plot_patterns(label,A,xy,syncpatterns,syncpatternsk,classes,classesk)

CC,ER = BC.latticeclasses(Cnonred,syncpatterns,syncpatternsk,classes,classesk,invclasses)

BC.plot_lattice(label,CC,ER,syncpatterns,classesk)

#@assert false

#####

# Ring of 6 nodes with next-nearest neighbors
# directed, regular, symmetric

label = "nicol_directed"
println("\n$(label)\n")

# builds adjacency matrix, uses A[source,target]
ND = 6
A = zeros(Int64,ND,ND);
A[1,2] = 1
A[2,3] = 1
A[3,4] = 1
A[4,5] = 1
A[5,6] = 1
A[6,1] = 1
A[3,1] = 1
A[4,2] = 1
A[5,3] = 1
A[6,4] = 1
A[1,5] = 1
A[2,6] = 1

sumA = sum(A,dims=1)
@assert allequal(sumA)

xy = [(cos(2*pi*t/ND),sin(2*pi*t/ND)) for t in 0:(ND-1)]

allelments = permutations(1:ND)
elments = BC.findsymmetries(A,allelments)
Nelments = length(elments)

sumA = sum(A,dims=2)

minsyncpattern = BC.findminimalpattern(A,true)

syncpatternsk = BC.findallpatterns(A,true)
Nsync = length(syncpatternsk)

syncpatterns = BC.createdictionary(A,syncpatternsk,elments)

C, Cnonred = BC.compareall(syncpatterns,syncpatternsk);

# Finds classes of conjugate patterns
classes, classesk, invclasses = BC.findclasses(syncpatterns,syncpatternsk,elments)
Nclass = length(classes)
println("Number of sync patterns : $(Nsync), number of classes : $(Nclass)")

BC.plot_network(label,A,xy)

BC.plot_patterns(label,A,xy,syncpatterns,syncpatternsk,classes,classesk)

CC,ER = BC.latticeclasses(Cnonred,syncpatterns,syncpatternsk,classes,classesk,invclasses)

BC.plot_lattice(label,CC,ER,syncpatterns,classesk)

#####

# Lodi, Sorrentino, Storace - 2021 - One-way dependent clusters and stability of cluster synchronization in directed networks.pdf
# directed, nonregular, nonsymmetric

label = "lodi"
println("\n$(label)\n")

# builds adjacency matrix, uses A[source,target]
ND = 5
A = zeros(Int64,ND,ND);
A[2,1] = 1
A[1,2] = 1
A[1,3] = 1
A[5,3] = 1
A[4,3] = 1
A[2,4] = 1
A[3,4] = 1
A[5,4] = 1
A[1,5] = 1
A[3,5] = 1
A[4,5] = 1

sumA = sum(A,dims=1)

xy = [(-1,1), (1,1), (-1,-1), (1,-1), (0,0)]

allelments = permutations(1:ND)
elments = BC.findsymmetries(A,allelments)
Nelments = length(elments)

sumA = sum(A,dims=2)

minsyncpattern = BC.findminimalpattern(A,true)

syncpatternsk = BC.findallpatterns(A,true)
Nsync = length(syncpatternsk)

syncpatterns = BC.createdictionary(A,syncpatternsk,elments)

C, Cnonred = BC.compareall(syncpatterns,syncpatternsk);

# Finds classes of conjugate patterns
classes, classesk, invclasses = BC.findclasses(syncpatterns,syncpatternsk,elments)
Nclass = length(classes)
println("Number of sync patterns : $(Nsync), number of classes : $(Nclass)")

BC.plot_network(label,A,xy)

BC.plot_patterns(label,A,xy,syncpatterns,syncpatternsk,classes,classesk)

CC,ER = BC.latticeclasses(Cnonred,syncpatterns,syncpatternsk,classes,classesk,invclasses)

BC.plot_lattice(label,CC,ER,syncpatterns,classesk)

#####

# Sorrentino et al. - 2016 - Complete characterization of the stability of cluster synchronization in complex dynamical networks.pdf
# undirected, nonregular, symmetric

label = "sorrentino"
println("\n$(label)\n")

# builds adjacency matrix, uses A[source,target]
ND = 5
A = zeros(Int64,ND,ND);
A[1,2] = A[2,1] = 1
A[2,3] = A[3,2] = 1
A[3,4] = A[4,3] = 1
A[4,1] = A[1,4] = 1
A[1,5] = A[5,1] = 1
A[2,5] = A[5,2] = 1
A[3,5] = A[5,3] = 1
A[4,5] = A[5,4] = 1

sumA = sum(A,dims=1)

xy = [(-1,1),(1,1),(1,-1),(-1,-1),(0,0)]

allelments = permutations(1:ND)
elments = BC.findsymmetries(A,allelments)
Nelments = length(elments)

sumA = sum(A,dims=2)

minsyncpattern = BC.findminimalpattern(A,true)

syncpatternsk = BC.findallpatterns(A,true)
Nsync = length(syncpatternsk)

syncpatterns = BC.createdictionary(A,syncpatternsk,elments)

C, Cnonred = BC.compareall(syncpatterns,syncpatternsk);

# Finds classes of conjugate patterns
classes, classesk, invclasses = BC.findclasses(syncpatterns,syncpatternsk,elments)
Nclass = length(classes)
println("Number of sync patterns : $(Nsync), number of classes : $(Nclass)")

BC.plot_network(label,A,xy)

BC.plot_patterns(label,A,xy,syncpatterns,syncpatternsk,classes,classesk)

CC,ER = BC.latticeclasses(Cnonred,syncpatterns,syncpatternsk,classes,classesk,invclasses)

BC.plot_lattice(label,CC,ER,syncpatterns,classesk)

#####

# Siddique et al. - 2018 - Symmetry- and Input-Cluster Synchronization in Networks.pdf
# undirected, nonregular, symmetric

label = "siddique"
println("\n$(label)\n")

# builds adjacency matrix, uses A[source,target]
ND = 10
A = [0 0 0 0 0 1 1 0 0 1;
0 0 0 0 0 1 1 0 0 1;
0 0 0 0 1 0 0 1 1 0;
0 0 0 0 1 0 0 1 1 0;
0 0 1 1 0 1 0 0 1 0;
1 1 0 0 1 0 0 0 0 1;
1 1 0 0 0 0 0 1 0 1;
0 0 1 1 0 0 1 0 1 0;
0 0 1 1 1 0 0 1 0 0;
1 1 0 0 0 1 1 0 0 0]

sumA = sum(A,dims=1)

xy = [(-0.5, -1),(0.5, -1),(-0.5, 1),(0.5, 1),(-1, 0.5),(-1, -0.5),(1, -0.5),(1, 0.5),(0, 0.5),(0, -0.5)]

allelments = permutations(1:ND)
elments = BC.findsymmetries(A,allelments)
Nelments = length(elments)

sumA = sum(A,dims=2)

minsyncpattern = BC.findminimalpattern(A,true)

syncpatternsk = BC.findallpatterns(A,true)
Nsync = length(syncpatternsk)

syncpatterns = BC.createdictionary(A,syncpatternsk,elments)

C, Cnonred = BC.compareall(syncpatterns,syncpatternsk);

# Finds classes of conjugate patterns
classes, classesk, invclasses = BC.findclasses(syncpatterns,syncpatternsk,elments)
Nclass = length(classes)
println("Number of sync patterns : $(Nsync), number of classes : $(Nclass)")

BC.plot_network(label,A,xy)

BC.plot_patterns(label,A,xy,syncpatterns,syncpatternsk,classes,classesk)

CC,ER = BC.latticeclasses(Cnonred,syncpatterns,syncpatternsk,classes,classesk,invclasses)

BC.plot_lattice(label,CC,ER,syncpatterns,classesk)

#####

# Schaub et al. - 2016 - Graph partitions and cluster synchronization in networks of oscillators
# Aguiar, Dias - 2018 - Synchronization and Equitable Partitions in Weighted Networks.pdf
# undirected, nonregular, symmetric, weighted

label = "nonreg_schaub_2"
println("\n$(label)\n")

# builds adjacency matrix
ND = 8
A = zeros(Int64,ND,ND);
A[1,2] = 1; A[2,1] = 1;
A[1,3] = 1; A[3,1] = 1;
A[1,4] = 1; A[4,1] = 1;
A[3,2] = 1; A[2,3] = 1;
A[4,2] = 1; A[2,4] = 1;
A[3,5] = -1; A[5,3] = -1;
A[4,5] = -1; A[5,4] = -1;
A[6,5] = 1; A[5,6] = 1;
A[5,7] = 1; A[7,5] = 1;
A[6,7] = 1; A[7,6] = 1;
A[8,5] = -1; A[5,8] = -1;

#A = inv(diagm(sumA[:,1]))*A

xy = [(-1,0.5),(-1,-0.5),(-0.5,1),(-0.5,-1),(0,0),(0.5,-0.5),(1,0),(0.5,0.5)]

allelments = permutations(1:ND)
elments = BC.findsymmetries(A,allelments)
Nelments = length(elments)

sumA = sum(A,dims=2)

minsyncpattern = BC.findminimalpattern(A,true) # diffusivecoupling=true/false changes everything!!

syncpatternsk = BC.findallpatterns(A,true)
Nsync = length(syncpatternsk)

syncpatterns = BC.createdictionary(A,syncpatternsk,elments)

C, Cnonred = BC.compareall(syncpatterns,syncpatternsk);

# Finds classes of conjugate patterns
classes, classesk, invclasses = BC.findclasses(syncpatterns,syncpatternsk,elments)
Nclass = length(classes)
println("Number of sync patterns : $(Nsync), number of classes : $(Nclass)")

BC.plot_network(label,A,xy)

BC.plot_patterns(label,A,xy,syncpatterns,syncpatternsk,classes,classesk)

CC,ER = BC.latticeclasses(Cnonred,syncpatterns,syncpatternsk,classes,classesk,invclasses)

BC.plot_lattice(label,CC,ER,syncpatterns,classesk)

#####

