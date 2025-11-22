import math
import numpy as np
import scipy as sp
from bmp import BMP, BMP_file_header, BMP_info_header


def generate_pixel_matrix(width: int, height: int) -> np.ndarray:
	px_matrix = np.random.randint(0, 2, (height, width))
	return px_matrix

def difference_metric(a: np.array, b: np.array) -> float:
	c = np.zeros(len(a))
	for i in range(len(a)):
		c[i] = max(a[i] / b[i] if b[i] != 0 else 0, b[i] / a[i] if a[i] != 0 else 0)
		print(f'Singular value {i}: {a[i]:10e} vs {b[i]:10e}, ratio = {c[i]:10e}')

	return np.linalg.norm(c, ord=2)

def svd_differnce(max_iterations):
	width = 800
	height = 533
	worst_matrix = np.zeros((height, width))
	worst_diff = 0

	for i in range(max_iterations):
		pixel_matrix = generate_pixel_matrix(width, height)
		U1, s1, Vh1 = np.linalg.svd(pixel_matrix, full_matrices=True)
		U2, s2, Vh2 = sp.linalg.svd(pixel_matrix, lapack_driver='gesvd', full_matrices=True)

		diff = difference_metric(s1, s2)
		if diff > worst_diff:
			worst_diff = diff
			worst_matrix = pixel_matrix

	header = BMP_file_header(b'BM', 62 + height * ((width + 7) // 8) + ((((width + 7) // 8) * 3) % 4) * height, 0, 0, 62)

	bmp = BMP(
		header,
		BMP_info_header(40, width, height, 1, 1, 0, header.file_size - header.pixel_data_offset, 0, 0, 0, 0),
		additional_header=b'\x00\x00\x00\x00\xff\xff\xff\x00',
		pixel_2d_array=np.round(worst_matrix).astype(int).tolist()
	)

	bmp.save('images/worst_svd_difference_random.bmp')

	return worst_diff

def large_cond_matrix(width: int, height: int, largest_sing_exp: float, smallest_sing_exp: float) -> np.ndarray:
	U, _ = np.linalg.qr(np.random.randn(height, height))
	U1 = U[:, :min(height, width)]
	Vt, _ = np.linalg.qr(np.random.randn(width, width))
	Vt = Vt[:min(height, width), :]
	k = min(height, width) // 2
	singular_values1 = np.logspace(largest_sing_exp, largest_sing_exp - 1, min(height, width) - k, dtype=np.float64)
	singular_values2 = np.logspace(smallest_sing_exp + 30, smallest_sing_exp, k, dtype=np.float64)
	singular_values = np.concatenate((singular_values1, singular_values2))
	S = np.diag(singular_values)
	matr = U1 @ S @ Vt
	max_el = max(matr.flatten())
	matr = matr / max_el
	matr = np.round(matr).astype(int)
	matr[matr == -1] = 0
	
	header = BMP_file_header(b'BM', 62 + height * ((width + 7) // 8) + ((((width + 7) // 8) * 3) % 4) * height, 0, 0, 62)

	bmp = BMP(
		header,
		BMP_info_header(40, width, height, 1, 1, 0, header.file_size - header.pixel_data_offset, 0, 0, 0, 0),
		additional_header=b'\x00\x00\x00\x00\xff\xff\xff\x00',
		pixel_2d_array=matr
	)

	bmp.save('images/large_cond_matrix.bmp')
	
	return matr

#bmp = BMP()
#bmp.read_bmp('images/white.bmp')
#U1, S1, Vh1 = np.linalg.svd(bmp.pixel_2d_array, full_matrices=True)
#U2, S2, Vh2 = sp.linalg.svd(bmp.pixel_2d_array, lapack_driver='gesvd', full_matrices=True)
#print("Difference metric white =", difference_metric(S1, S2), "\n")

#bmp.read_bmp('images/4.bmp')
#U1, S1, Vh1 = np.linalg.svd(bmp.pixel_2d_array, full_matrices=True)
#U2, S2, Vh2 = sp.linalg.svd(bmp.pixel_2d_array, lapack_driver='gesvd', full_matrices=True)
#print("Difference metric bmp small rank =", difference_metric(S1, S2), "\n")
while True:
	#mat = large_cond_matrix(800, 533, 2, -100)
	bmp = BMP()
	bmp.read_bmp('images/large_cond_matrix.bmp')
	mat = bmp.pixel_2d_array
	U1, S1, Vh1 = np.linalg.svd(mat, full_matrices=True)
	U2, S2, Vh2 = sp.linalg.svd(mat, lapack_driver='gesvd', full_matrices=True)
	diff = difference_metric(S1, S2)
	print("Difference metric large cond =", diff, "\n")
	if diff > 100:
		break

#print("Difference metric random =", svd_differnce(10))