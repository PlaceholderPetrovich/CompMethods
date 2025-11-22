include("SplineApproximation.jl")
using Plots
using LinearAlgebra
using Printf
using .SplineApproximation: B_spline, functional_control_point, MaxAE

struct Fredholm2
	a::Float64
	b::Float64
	λ::Float64
	f::Function
	K::Function
	φ::Function
end

struct Fredholm1
	a::Float64
	b::Float64
	K::Function
	f::Function
	φ::Function
end

fredholms1 = [
	Fredholm1(0, 1, (t, x) -> x*t + x^2 * t^2, x -> 2/3 * x + 2/5 * x^2, x -> 2x),
	Fredholm1(0, 1, (t, x) -> exp(-abs(x-t)), x -> 2-exp(-x)-exp(x-1), x -> 1)
]

fredholms2 = [
	Fredholm2(0, pi/2, 1, x -> sin(x), (t, x) -> sin(t)cos(x), x -> 2sin(x)),
	Fredholm2(0, 1, .5, x -> exp(x), (t, x) -> exp(t+x), x -> 2*exp(x) / (2 - 0.5(exp(2) - 1))),
	Fredholm2(0, 1, 1, x -> x^2, (t, x) -> 1 + t*x, x -> x^2 - 2/3 * x - 25/18)
]

function indef_integral_11(h, x)
	return (x^5) / (20h^4)
end

function integral_11(h)
	return indef_integral_11(h, h) - indef_integral_11(h, 0)
end

function indef_integral_12(h, x)
	return ((x^3*h^2) / 3 + (x^4*h) / 2 - (2x^5) / 5) / (4h^4)
end

function integral_12(h)
	return indef_integral_12(h, h) - indef_integral_12(h, 0)
end

function indef_integral_13(h, x)
	return ((x^3*h^2)/3 - (x^4*h) / 2 + (x^5) / 5) / (4h^4)
end

function integral_13(h)
	return indef_integral_13(h, h) - indef_integral_13(h, 0)
end

function indef_integral_22(h, x)
	return (x*(5h^4 + 10h^3*x-10h*x^3+4*x^4)) / (20h^4)
end

function integral_22(h)
	return indef_integral_22(h, h) - indef_integral_22(h, 0)
end

function indef_integral_23(h, x)
	return ((-x^3*5*h^2) / 3 + x*h^4 + (x^4*3h) / 2 - (2x^5)/ 5) / (4h^4)
end

function integral_23(h)
	return indef_integral_23(h, h) - indef_integral_23(h, 0)
end

function indef_integral_33(h, x)
	return ((x-h)^5) / (20h^4)
end

function integral_33(h)
	return indef_integral_33(h, h) - indef_integral_33(h, 0)
end

function get_W(h, n)
	W = zeros(Float64, n, n)
	for i in 1:n
		if i > 2
			W[i, i - 2]	= integral_13(h)
		end
		if i > 1
			W[i, i - 1] = integral_12(h)
			if i < n
				W[i, i - 1] += integral_23(h)
			end
		end
		W[i, i] = integral_11(h)
		if i < n
			W[i, i] += integral_22(h)
			if i < n - 1
				W[i, i] += integral_33(h)
			end
		end
	end
	for i in 1:n
		for j in i+1:n
			W[i, j] = W[j, i]
		end
	end
	return W
end

harr = [0.5]
counter = 0
println("Fredholm II")
println("f\th\tMaxAE")
#for fredholm2 in fredholms2
#	global counter += 1
#	x = fredholm2.a:0.001:fredholm2.b
#	plot(x, fredholm2.φ, label="φ(x)", linewidth=4, title="$(counter)")
#	for h in harr
#		knots = fredholm2.a:h:fredholm2.b
#		knots = [fredholm2.a; fredholm2.a; knots; fredholm2.b; fredholm2.b]
#		if knots[length(knots)] != knots[length(knots)-2]
#			knots = [knots; fredholm2.b]
#		end
#		n = length(knots) - 3
#		K = zeros(Float64, n, n)
#		for i in 1:n
#			for j in 1:n
#				K[i, j] = functional_control_point(x -> fredholm2.K(knots[i], x), j, knots)
#			end
#		end
#		f_points = Float64[]
#		for i in 1:n
#			push!(f_points, functional_control_point(fredholm2.f, i, knots))
#		end
#		W = get_W(h, n)
#		M = fredholm2.λ * K * W
#		Id = Matrix{Float64}(I, n, n)
#		coefs = (Id - M) \ f_points
#		appr_spline(x) = B_spline(x, fredholm2.a, fredholm2.b, h, knots, coefs)
#		print("$(counter)\t$(h)\t$(@sprintf "%.6f\n" round(MaxAE(appr_spline, fredholm2.φ, h, fredholm2.a, fredholm2.b), digits=6))")
#		plot!(x, appr_spline, label="h=$(h)", linewidth=2)
#	end
#	savefig("integral_equations/plots/$(counter).png")
#end

println("Fredholm I")
for fredholm1 in fredholms1
	global counter += 1
	x = fredholm1.a:0.001:fredholm1.b
	plot(x, fredholm1.φ, label="φ(x)", linewidth=4, title="$(counter)")
	for h in harr
		knots = fredholm1.a:h:fredholm1.b
		knots = [fredholm1.a; fredholm1.a; knots; fredholm1.b; fredholm1.b]
		if knots[length(knots)] != knots[length(knots)-2]
			knots = [knots; fredholm1.b]
		end
		n = length(knots) - 3
		K = zeros(Float64, n, n)
		for i in 1:n
			for j in 1:n
				K[i, j] = functional_control_point(x -> fredholm1.K(knots[i], x), j, knots)
			end
		end
		f_points = Float64[]
		for i in 1:n
			push!(f_points, functional_control_point(fredholm1.f, i, knots))
		end
		W = get_W(h, n)
		M = K * W
		println(K, W)
		if det(M) != 0
			coefs = M \ f_points
			appr_spline(x) = B_spline(x, fredholm1.a, fredholm1.b, h, knots, coefs)
			print("$(counter)\t$(h)\t$(@sprintf "%.6f\n" round(MaxAE(appr_spline, fredholm1.φ, h, fredholm1.a, fredholm1.b), digits=6))")
			plot!(x, appr_spline, label="h=$(h)", linewidth=2)
		end
	end
	savefig("integral_equations/plots/$(counter).png")
end