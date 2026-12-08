# functions in development stage

function f4_from_f2(X::MPolyRingElem, Y::MPolyRingElem, 
                Z::MPolyRingElem, W::MPolyRingElem )
   
    return 1//2* (X + Y - Z - W)
end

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
