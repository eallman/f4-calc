# Dec 7,2026:     updated 4-1 cycle to make a hybrid
# Nov 29, 2026:   f3 computations on 3-cycle, then tree
# Sept 29, 2026:  f2 computations now using Julia
#
# Aug 26, 2026:   original Singular file

using Oscar

include("fns_f4_dev.jl");

##

# # JAR example
# using PhyloNetworks
# using PhyloPlots

# ntwk = readnewick("(c,((d,((a,b))#H1),#H1));")

# plot(ntwk,style=:fulltree,curved=:none,
#        majorhybridedgecolor = "deeppink4", minorhybridedgecolor = "deeppink4",
#       tipoffset=0.2,
#       edgecex=1.1, edgewidth=2, 
#       nodecex = 1.2 );

# Example for notess
# 3-cycle with a hybrid (NOT Patterson)
#
#     c           d
#      \         /
#       \__l1___/
#        \     /
#         \   /  
#          \ /    
#           | l     
#           |
#          / \
#         /   \
#        b     a
#    

println("     c           d   ")
println("      \\         /   ")
println("       \\__l1___/    ")
println("        \\     /     ")
println("         \\   /      ")
println("          \\ /       ")  
println("           | l       ")   
println("           |         ")
println("          / \\       ")
println("         /   \\      ")
println("        b     a      ")
println("                     ")

# ring declarations
R2, (f2_ac, f2_ad, f2_bc, f2_bd) = 
    polynomial_ring(QQ,[:f2_ac, :f2_ad, :f2_bc, :f2_bd],
    internal_ordering=:degrevlex
    )

R, (f2_ab, f2_ac, f2_ad, f2_bc, f2_bd, f2_cd, a, b, c, d, γ, l, l1, h1, h2) = 
    polynomial_ring(QQ,[:f2_ab, :f2_ac, :f2_ad, :f2_bc, :f2_bd, :f2_cd, 
                :a, :b, :c, :d, :γ, :l, :l1, :h1, :h2],
    internal_ordering=:degrevlex
    )

println("Ring R: \n")
println("Variables:    ", symbols(R))
println("Var Count:    ", nvars(R))
# println("Base Field:   ", base_ring(R))
# println("Term Order:   ", internal_ordering(R))

# f2 parameterizations 
p2_ab = a + b
p2_ac = a + c + l + γ^2*h1 + (1-γ)^2*(h2+l1)
p2_ad = a + d + l + γ^2*(h1+l1) + (1-γ)^2*h2
p2_bc = b + c + l + γ^2*h1 + (1-γ)^2*(h2+l1)
p2_bd = b + d + l + γ^2*(h1+l1) + (1-γ)^2*(h2)
p2_cd = c + d + l1

# f4 parameterizations
p4_abcd = 1//2*(p2_ad + p2_bc - p2_ac - p2_bd)
p4_acdb = 1//2*(p2_ab + p2_cd - p2_ad - p2_bc)
p4_adbc = 1//2*(p2_ac + p2_bd - p2_ab - p2_cd)


E2 = [    p2_ab, p2_ac, p2_ad, p2_bc, p2_bd, p2_cd ]

# E[1] - E[2]
# E[1] - E[3]
# E[2] - E[3]

E4 = [p4_abcd, p4_acdb, p4_adbc]
E4[2] + E4[3]
E4[1]

foreach(println, E4)


##
LL = solve_linear(E4[2],l)


LL1 = ((1 - γ)^2 * h2 + (1//2) * γ^2 * h1 + l) // (γ * (1 - γ))

g1(γ,l,h1, h2, l1) = 0
g2(γ,l,h1,h2,l1) = -γ^2*l1 - 1//2*γ^2*h1 - γ^2*h2 + γ*l1 + 2*γ*h2 - l - h2
g3(γ,l,h1,h2,l1) = γ^2*l1 + 1//2*γ^2*h1 + γ^2*h2 - γ*l1 - 2*γ*h2 + l + h2

println(g3(1//2,l,h1,h2,l1))
println(g3(1//10,l,h1,h2,l1))
println(g3(9//10,l,h1,h2,l1))
println(g3(1,l,h1,h2,l1))

v = [γ,l,h1,h2,l1]
G, L, H1, H2 = 1//2, 1, 1, 1

L1 = evaluate(numerator(LL1), v, vals) // evaluate(denominator(LL1), v, vals)

vals = [G,L,H1,H2,L1]
g3(vals...)
g2(vals...)



##

function format_pos_neg(p::MPolyRingElem)
    pos_terms = [c * m for (c, m) in zip(coefficients(p), monomials(p)) if c > 0]
    neg_terms = [(-c) * m for (c, m) in zip(coefficients(p), monomials(p)) if c < 0]

    pos_str = isempty(pos_terms) ? "" : string(sum(pos_terms))
    neg_str = isempty(neg_terms) ? "" : " - " * join(string.(neg_terms), " - ")

    # Clean leading " - " if there were no positive terms
    result = pos_str * neg_str
    return isempty(pos_terms) ? lstrip(result) : result
end

function solve_linear(p::MPolyRingElem, var::MPolyRingElem)
    degree(p, var) == 1 || error("Polynomial is not linear in $var")
    A = derivative(p, var)
    B = evaluate(p, [var], [0])
    return -B // A
end
##
using Symbolics

##
# 3-cycle first
# 3-cycle with a hybrid (NOT Patterson)
#
#           c
#          /
#         / 
#        /__l1__
#        \     /\
#         \   /  \
#          \ /    \
#           |      b
#           |
#           a

println("           c         ")
println("          /          ")
println("         /           ")
println("        /__l1___      ")
println("        \\     /\\     ")
println("         \\   /  \\    ")
println("          \\ /    \\    ")
println("           |      b   ")
println("           |          ")
println("           a          ")

# ring declarations

R, (f2_ab, f2_ac, f2_ad, f2_bc, f2_bd, f2_cd, a, b, c, d,γ,h1,h2,l1) = 
    polynomial_ring(QQ,[:f2_ab, :f2_ac, :f2_ad, :f2_bc, :f2_bd, :f2_cd, :a, :b, :c, :d,:γ, :h1, :h2, :l1],
    internal_ordering=:degrevlex
    )

println("Ring R: \n")
println("Variables:    ", symbols(R))
println("Var Count:    ", nvars(R))
# println("Base Field:   ", base_ring(R))
# println("Term Order:   ", internal_ordering(R))

# f2 parameterizations 
p2_ab = a + b + γ^2*(h1+l1) + (1-γ)^2 * h2
p2_ac = a + c + γ^2*(h1) + (1-γ)^2*(h2+l1)
p2_ad = 0
p2_bc = b + c + l1
p2_bd = 0
p2_cd = 0

# f4 parameterizations
# p4_abcd = (p2_ad + p2_bc - p2_ac - p2_bd)
# p4_acdb = (p2_ab + p2_cd - p2_ad - p2_bc)
# p4_adbc = (p2_ac + p2_bd - p2_ab - p2_cd)

# f3 parameterizations
# f4_baca = f3_a_bc
println("\n**** Watch for multiplication by 1/2   ****\n")
p3_a_bc = 1//2(p2_ab + p2_ac - p2_bc)

# function for p3_a_bc
g3(γ, h1, h2, l1, a) = 1//2*(2*γ^2*h1 + 2*γ^2*h2 + 2*γ^2*l1 - 4*γ*h2 - 2*γ*l1 + 2*a + 2*h2)
g3(0,h1,h2,l1,a)
g3(1,h1,h2,l1,a)

println(g3(1//2,h1,h2,l1,a))
println(g3(1//10,h1,h2,l1,a))
println(g3(9//10,h1,h2,l1,a))

# using Symbolics
# @variables p q
# println(g3(p/q,h1,h2,l1,a))

##

# Timer setup
t_start = time()

# Tree 
#    a         c
#     \__z___/ 
#     /       \ 
#    b         d

# ring declarations
R2, (f2_ac, f2_ad, f2_bc, f2_bd) = 
    polynomial_ring(QQ,[:f2_ac, :f2_ad, :f2_bc, :f2_bd],
    internal_ordering=:degrevlex
    )

R, (f2_ab, f2_ac, f2_ad, f2_bc, f2_bd, f2_cd, a, b, z, c, d) = 
    polynomial_ring(QQ,[:f2_ab, :f2_ac, :f2_ad, :f2_bc, :f2_bd, :f2_cd, :a, :b, :z, :c, :d],
    internal_ordering=:degrevlex
    )

println("Ring R: \n")
println("Variables:    ", symbols(R))
println("Var Count:    ", nvars(R))
println("Base Field:   ", base_ring(R))
println("Term Order:   ", internal_ordering(R))

##
# f2 parameterizations 
p2_ab = a + b
p2_ac = a + z + c
p2_ad = a + z + d
p2_bc = b + z + c
p2_bd = b + z + d
p2_cd = c + d

# f4 parameterizations
p4_abcd = 1//2*(p2_ad + p2_bc - p2_ac - p2_bd)
p4_acdb = 1//2*(p2_ab + p2_cd - p2_ad - p2_bc)
p4_adbc = 1//2*(p2_ac + p2_bd - p2_ab - p2_cd)



#=
S, (f4_abcd, f4_acdb, f4_adbc, a,b,z,c,d) =
    polynomial_ring(QQ,[:f4_abcd, :f4_acdb, :f4_adbc, :a,:b,:z,:c,:d)

phi = hom(R,S,[0,0,0,0,0,0,a,b,z,c,d])

s4_abcd = phi(p4_abcd)
s4_acdb = phi(p4_acdb)
s4_adbc = phi(p4_adbc)

Jbig = ideal(f4_abcd-s4_abcd,f4_acdb-s4_acdb,f4_adbc-s4_adbc)
J = eliminate(Jbig,[a,b,c,d,z])
dim(J)-5
=#

##
# f2 ideal
T = ideal(R, [
    f2_ab - p2_ab, 
    f2_ac - p2_ac, 
    f2_ad - p2_ad, 
    f2_bc - p2_bc, 
    f2_bd - p2_bd, 
    f2_cd - p2_cd
])

# eliminate parameters (BLs)
I = eliminate(T, [a, b, z, c, d])

println("\nIdeal Generators on 4-taxon tree ab|cd:")
println(I)

# Print execution time
println("\nElapsed time: ", time() - t_start, " seconds")

# J = ideal(R, [p2_ab, p2_ad, p2_ad, p2_bc, p2_bd, p2_cd])
# gJ = groebner_basis(J)
# dim(ideal(gJ))

##
# Now do the 4₁-cycle:

# update 12/7:  using traditional notation, not well vetted.

println("              c               ")
println("              |               ")
println("         l1  / \\ l2          ")
println("        b --    -- d          ")
println("         h1  \\ / h2           ")
println("              |               ")
println("              a               ")
println("                              ")

R3, (f2_ab, f2_ac, f2_ad, f2_bc, f2_bd, f2_cd,γ, h1, h2, l1, l2) = 
    polynomial_ring(QQ,[:f2_ab, :f2_ac, :f2_ad, :f2_bc, :f2_bd, :f2_cd, 
    :γ, :h1, :h2, :l1, :l2],
    internal_ordering=:degrevlex
    )

R2, (f2_ab, f2_ac, f2_ad, f2_bc, f2_bd, f2_cd,γ, h1, h2, l1, l2, a, b, c, d) = 
    polynomial_ring(QQ,[:f2_ab, :f2_ac, :f2_ad, :f2_bc, :f2_bd, :f2_cd, 
    :γ, :h1, :h2, :l1, :l2, :a, :b, :c, :d],
    internal_ordering=:degrevlex
    )

println("Ring R2: \n")
println("Variables:    ", symbols(R2))
println("Var Count:    ", nvars(R2))
# println("Base Field:   ", base_ring(R2))
# println("Term Order:   ", internal_ordering(R2))

p2_ab = a + b + γ^2*h1 + (1-γ)^2*(h2+l2+l1)
p2_ac = a + c + γ^2*(h1+l1)+ (1 - γ)^2*(h2+l2)
p2_ad = a + d + γ^2*(h1+l1+l2) + (1-γ)^2*h2
p2_bc = b + c + l1
p2_bd = b + d + l1 + l2
p2_cd = c + d + l2

# f2 ideal
T = ideal(R2, [
    f2_ab - p2_ab, 
    f2_ac - p2_ac, 
    f2_ad - p2_ad, 
    f2_bc - p2_bc, 
    f2_bd - p2_bd, 
    f2_cd - p2_cd
])

t_start = time()

# eliminate parameters (BLs)
I = eliminate(T, [a, b, c, d, γ, h1, h2, l1, l2])

println("\nIdeal Generators on 4₁-cycle [c hybrid of a,b, d outgroup]:")
println(I)

# Print execution time
println("\nElapsed time: ", time() - t_start, " seconds")

##

# f4 parameterizations
p4_abcd = 1//2*(p2_ad + p2_bc - p2_ac - p2_bd)
p4_acdb = 1//2*(p2_ab + p2_cd - p2_ad - p2_bc)
p4_adbc = 1//2*(p2_ac + p2_bd - p2_ab - p2_cd)

p4_abdc = -p4_abcd
p4_acbd = -p4_acdb
p4_adcb = -p4_adbc

E2 = [    p2_ab, p2_ac, p2_ad, p2_bc, p2_bd, p2_cd ]

E4 = [p4_abcd, p4_acdb, p4_adbc]

foreach(println, E4)

# for checking formulas Section 5 in ToB id
println("f4_adcb, f4_acdb, f4_abdc")
for x in [p4_adcb, p4_acdb, p4_abdc] println(x) end

##
psi = hom(R2, R3, vcat(gens(R3), fill(zero(R3), 4)))
TT = psi(T)

II = eliminate(TT, gens(R3)[7:11])

q2_ab = psi(p2_ab)
q2_ac = psi(p2_ac)
q2_ad = psi(p2_ad)
q2_bc = psi(p2_bc)
q2_bd = psi(p2_bd)
q2_cd = psi(p2_cd)

println(" ")

##

# 5-cycle 
#    
#         c  l2  d
#          \____/
#           |   |
#         l1|   |l3
#        b - \ / - e
#             |
#             a   
#
#  γ^2 h1 + (1-γ)^2 h2 +a


# R4, (f2_ab, f2_ac, f2_ad, f2_bc, f2_bd, f2_cd,γ, h1, h2, l1, l2) = 
#     polynomial_ring(QQ,[:f2_ab, :f2_ac, :f2_ad, :f2_bc, :f2_bd, :f2_cd, 
#     :γ, :h1, :h2, :l1, :l2],
#     internal_ordering=:degrevlex
#     )

R5, (f2_ab, f2_ac, f2_ad, f2_ae, f2_bc, f2_bd, f2_be, f2_cd, f2_ce, f2_de,γ, h1, h2, l1, l2, l3, a, b, c, d, e) = 
    polynomial_ring(QQ,[:f2_ab, :f2_ac, :f2_ad, :f2_be, :f2_bc, :f2_bd, :f2_be, :f2_cd, :f2_ce, :f2_de,
    :γ, :h1, :h2, :l1, :l2, :l3, :a, :b, :c, :d, :e],
    internal_ordering=:degrevlex
    )


println("Ring R5: \n")
println("Variables:    ", symbols(R5))
println("Var Count:    ", nvars(R5))

p2_ab = a + b + γ^2*h1 + (1-γ)^2*(h2+l1+l2+l3)
p2_ac = a + c + γ^2*(h1+l1) +(1-γ)^2*(h2+l3+l2)
p2_ad = a + d + γ^2*(h1+l1+l2) + (1-γ)^2*(h2+l3)
p2_ae = a + e + γ^2*(h1+l1+l2+l3) + (1-γ)^2*h2

p2_bc = b + c + l1
p2_bd = b + d + l1+l2
p2_be = b + e + l1+l2+l3

p2_cd = c + d + l2
p2_ce = c + e + l2+l3

p2_de = d + e + l3

# f2 ideal
T5 = ideal(R5, [
    f2_ab - p2_ab, 
    f2_ac - p2_ac, 
    f2_ad - p2_ad, 
    f2_ae - p2_ae,    
    f2_bc - p2_bc, 
    f2_bd - p2_bd,
    f2_be - p2_be, 
    f2_cd - p2_cd,
    f2_ce - p2_ce,
    f2_de - p2_de
])


t_start = time()

# eliminate parameters (BLs)
I5 = eliminate(T5, [a, b, c, d, e, γ, h1, h2, l1, l2, l3])

# Print execution time
println("\nElapsed time: ", time() - t_start, " seconds")

println("\nIdeal Generators on 5₁-cycle [a hybrid of b,e   [alphabetical clockwise]]:")
println(I5)

dim(I5) - 11

##

L1 = eliminate(T5, [a, b, c, d, e, γ, h1, h2, l2, l3])
L2 = eliminate(T5, [a, b, c, d, e, γ, h1, h2, l1, l3])
L3 = eliminate(T5, [a, b, c, d, e, γ, h1, h2, l1, l2])

H1 = eliminate(T5, [a, b, c, d, e, γ, h2, l1, l2, l3])
H2 = eliminate(T5, [a, b, c, d, e, γ, h1, l1, l2, l3])   # solve for h2 as a function of f2_x y

G  = eliminate(T5, [a, b, c, d, e, h1, h2, l1, l2, l3])

println("Totally mimics the 5-cycle for concordance factors.  No surprise here.")


# f4 parameterizations
# p4_abcd = 1//2*(p2_ad + p2_bc - p2_ac - p2_bd)
# p4_acdb = 1//2*(p2_ab + p2_cd - p2_ad - p2_bc)
# p4_adbc = 1//2*(p2_ac + p2_bd - p2_ab - p2_cd)

# p4_abdc = -p4_abcd
# p4_acbd = -p4_acdb
# p4_adcb = -p4_adbc

# {a,b,c,d}
p4_abcd = f4_from_f2(p2_ad, p2_bc, p2_ac, p2_bd)
p4_acdb = f4_from_f2(p2_ab, p2_cd, p2_ad, p2_bc)
p4_adbc = f4_from_f2(p2_ac, p2_bd, p2_ab, p2_cd)
#
p4_abdc = -p4_abcd
p4_acbd = -p4_acdb
p4_adcb = -p4_adbc

# {a,b,c,e}
p4_abce = f4_from_f2(p2_ae, p2_bc, p2_ac, p2_be)
p4_aceb = f4_from_f2(p2_ab, p2_ce, p2_ae, p2_bc)
p4_aebc = f4_from_f2(p2_ac, p2_be, p2_ab, p2_ce)

p4_abec = -p4_abce
p4_acbe = -p4_aceb
p4_aecb = -p4_aebc

# {a,b,d,e}
p4_abde = f4_from_f2(p2_ae, p2_bd, p2_ad, p2_be)
p4_adeb = f4_from_f2(p2_ab, p2_de, p2_ae, p2_bd)
p4_aebd = f4_from_f2(p2_ad, p2_be, p2_ab, p2_de)

p4_abed = -p4_abde
p4_adbe = -p4_adeb
p4_aedb = -p4_aebd

# {a,c,d,e}
p4_acde = f4_from_f2(p2_ae, p2_cd, p2_ad, p2_ce)
p4_adec = f4_from_f2(p2_ac, p2_de, p2_ae, p2_cd)
p4_aecd = f4_from_f2(p2_ad, p2_ce, p2_ac, p2_de)

p4_aced = -p4_acde
p4_adce = -p4_adec
p4_aedc = -p4_aecd

# {b,c,d,e}
p4_bcde = f4_from_f2(p2_be, p2_cd, p2_bd, p2_ce)
p4_bdec = f4_from_f2(p2_bc, p2_de, p2_be, p2_cd)
p4_becd = f4_from_f2(p2_bd, p2_ce, p2_bc, p2_de)

p4_bced = -p4_bcde
p4_bdce = -p4_bdec
p4_bedc = -p4_becd

p4_abce 
p4_ceab
p4_cedb

