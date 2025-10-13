using Plots
using Base.Threads
using Printf

struct Given_func
	a::Float64
	b::Float64
	f::Function
end

f1 = Given_func(-1.0, 1.0, x -> abs(x) <= 1 ? exp(-1/(1 - x^2)) : 0)
f2 = Given_func(-2*pi, 2*pi, x -> sin(x))
f3 = Given_func(0.0, 1.0, x -> exp(x))
f4 = Given_func(0.0, 1.0, x -> x^2 - x + 1)
f5 = Given_func(0.0, 1.0, x -> x)
fb1 = Given_func(0.0, 1.0, (x, h) -> cos(pi * x / h))
fb2 = Given_func(0.0, 1.0, (x, h) -> (2 + sqrt(3))^(2 * x / h))
fb3 = Given_func(0.0, 1.0, (x, h) -> x != 0 ? sin(1.0 / x) : 0)
fb4 = Given_func(-0.1, 0.1, (x, h) -> abs(x))
fb5 = Given_func(-1.0, 1.0, (x, h) -> 2 * abs(x/0.1 - floor(x/0.1 + 0.5)) - 1)

basic_functions = Dict(f1 => "Poisson kernel", f2 => "sin(x)", f3 => "e^x", f4 => "x^2 - x + 1", f5 => "x")

bad_functions = Dict(fb1 => "cos(pi * x / h)", fb2 => "(2+sqrt(3))^(2x/h)", fb3 => "sin(1 / x)", fb4 => "|x|", fb5 => "linear spline")

knots = []

control_points = []

function q_bspline(j, x, h)
	if knots[j] <= x < knots[j + 1]
		return (((x - knots[j])/h)^2) / 2
	elseif knots[j + 1] <= x < knots[j + 2]
		return 1/2 - ((x - knots[j + 1]) / h)^2 + (x - knots[j + 1]) / h
	elseif knots[j + 2] <= x <= knots[j + 3]
		return ((1 - (x - knots[j + 2]) / h)^2) / 2
	end
	return 0
end

function MaxAE(f1, f2, h, a, b)
	🕸️ = a:h / 10.0:b
	💩 = 0
	@threads for x in 🕸️
		cur = abs(f1(x) - f2(x))
		💩 = max(💩, cur)
	end
	return 💩
end

function MAE(f1, f2, h, a, b)
	🕸️ = a:h / 10.0:b
	💩 = 0
	@threads for x in 🕸️
		cur = abs(f1(x) - f2(x))
		💩 += cur
	end
	return 💩 / length(🕸️)
end

function MSE(f1, f2, h, a, b)
	🕸️ = a:h / 10.0:b
	💩 = 0
	@threads for x in 🕸️
		cur = f1(x) - f2(x)
		💩 += cur^2
	end
	return 💩 / length(🕸️)
end

function func_ctrlp(f, j)
	if j == 1
		return f(knots[1])
	elseif 1 < j < length(knots) - 1
		return (-f(knots[j + 1]) + 4*f((knots[j + 1] + knots[j + 2]) / 2) - f(knots[j + 2])) / 2
	else
		return f(knots[-1])
	end
end

function init_control_points(m, f)
	n = length(knots) - 2
	control_points_temp = Vector{Any}(undef, n)
	if m == "var dim"
		@threads for j in 1:n
			control_points_temp[j] = f((knots[j + 1] + knots[j + 2]) / 2)
		end
	else
		@threads for j in 1:n
			control_points_temp[j] = func_ctrlp(f, j)
		end
	end
	global control_points = control_points_temp
end

function knot_bin_search(x, st, mid, en)
	if st == en
		return st - 1
	elseif x > knots[mid]
		return knot_bin_search(x, mid + 1, Int(floor((mid + 1 + en) / 2)), en)
	else
		return knot_bin_search(x, st, Int(floor((st + mid) / 2)), mid)
	end
end

function B_spline(x, h)
	i = 3
	if x != knots[1]
		i = knot_bin_search(x, 3, Int(floor((2 + length(knots)) / 2)), length(knots) - 2)
	end
	res = 0.0
	for j in i - 2:i
		res += control_points[j] * q_bspline(j, x, h)
	end
	return res
end

function make_spline(m, f, h)
	init_control_points(m, f)
	return x -> B_spline(x, h)
end

function make1param(f, q)
	return x -> f(x, q)
end

function err_repr(x)
	if x <= 1000.0
		return @sprintf "%.6f" round(x, digits = 6)
	end
	i::BigInt = 1
	j = 1
	x = BigInt(round(x))
	while i < x
		j += 1
		i *= 10
	end
	if i != x
		i /= 10
		j -= 1
	end
	res = "~$(Int(round(x / i)))e+$(j)"
	if length(res) < 8
		res = "$(res)\t"
	end
	return res
end

harr = [1.0, 0.5, 0.1, 0.01]

println("function\t\th\tMaxAE\t\tMAE\t\tMSE\t\tmethod")
for m in ["var dim", "3-point func"]
	for (f_struct, name) in basic_functions
		x = f_struct.a:0.001:f_struct.b
		plot(x, f_struct.f, label="$(name)", linewidth=4, title="$(name) $(m) approximation")
		for h in harr
			global knots = f_struct.a:h:f_struct.b
			global knots = [f_struct.a; f_struct.a; knots; f_struct.b; f_struct.b]
			spline(x) = make_spline(m, f_struct.f, h)(x)
			plot!(x, spline, label="h = $(h)", linewidth=2)
			savefig("plots/$(name) $(m).png")
			maxae = MaxAE(f_struct.f, spline, h, f_struct.a, f_struct.b)
			mae = MAE(f_struct.f, spline, h, f_struct.a, f_struct.b)
			mse = MSE(f_struct.f, spline, h, f_struct.a, f_struct.b)
			maxae_s = @sprintf "%.6f" round(maxae, digits = 6)
			mae_s = @sprintf "%.6f" round(mae, digits = 6)
			mse_s = @sprintf "%.6f" round(mse, digits = 6)
			println("$(name)$(length(name) <= 8 ? "\t" : "")\t\t$(h)\t$(maxae_s)\t$(mae_s)\t$(mse_s)\t$(m)")
		end
	end
	c = 0
	for (f_struct, name) in bad_functions
		c += 1
		h = 0.01
		x = f_struct.a:h:f_struct.b
		f1p = make1param(f_struct.f, h)
		plot(x, f1p, label="$(name)", linewidth=4, title="$(name) $(m) approximation")
		global knots = f_struct.a:h:f_struct.b
		global knots = [f_struct.a; f_struct.a; knots; f_struct.b; f_struct.b]
		spline(x) = make_spline(m, f1p, h)(x)
		plot!(x, spline, label="h = $(h)", linewidth=2)
		savefig("plots/bad f$(c) $(m).png")
		maxae = MaxAE(f1p, spline, h, f_struct.a, f_struct.b)
		mae = MAE(f1p, spline, h, f_struct.a, f_struct.b)
		mse = MSE(f1p, spline, h, f_struct.a, f_struct.b)
		println("$(name)$(length(name) <= 8 ? "\t" : "")$(length(name) >= 16 ? "" : "\t")\t$(h)\t$(err_repr(maxae))\t$(err_repr(mae))\t$(err_repr(mse))\t$(m)")
	end
end