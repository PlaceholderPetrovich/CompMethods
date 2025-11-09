module SplineApproximation

export B_spline, functional_control_point, MaxAE


function MaxAE(f1, f2, h, a, b)
	🕸️ = a:h / 10.0:b
	💩 = 0
	for x in 🕸️
		cur = abs(f1(x) - f2(x))
		💩 = max(💩, cur)
	end
	return 💩
end

function quadratic_bspline(x, j, h, knots)
	if knots[j] <= x < knots[j + 1]
		return (((x - knots[j]) / h)^2) / 2
	elseif knots[j + 1] <= x < knots[j + 2]
		return 1/2 - ((x - knots[j + 1]) / h)^2 + (x - knots[j + 1]) / h
	elseif knots[j + 2] <= x <= knots[j + 3]
		return ((1 - (x - knots[j + 2]) / h)^2) / 2
	end
	return 0
end

function functional_control_point(f, j, knots)
	if j == 1
		return f(knots[1])
	elseif 1 < j < length(knots) - 3
		return (-f(knots[j - 1]) + 4*f((knots[j] + knots[j + 1]) / 2) - f(knots[j + 1])) / 2
	else
		return f(knots[length(knots) - 3])
	end
end

function B_spline(x, a, b, h, knots, control_points)
	i = 3 + Int(floor((x - a) / h))
	if x == b
		i -= 1
	end
	res = 0.0
	for j in i - 2:i
		res += control_points[j] * quadratic_bspline(x, j, h, knots)
	end
	return res
end

end