import struct
import numpy as np
from bmp import BMP, BMP_file_header, BMP_info_header, Pixel


def encrypt_bmp(bmp: BMP, N: int, name: str = None):
	data_array = []
	m = bmp.info_header.height
	n = bmp.info_header.width
	k = (bmp.file_header.file_size - 13 * N) // (4 * N * (m + n + 1)) if bmp.info_header.bits_per_pixel == 24 else (bmp.file_header.file_size) // (32 * N * (m + n + 1))
	
	if bmp.info_header.bits_per_pixel == 24:
		for row in bmp.pixel_2d_array:
			row_array = []
			for pixel in row:
				row_array.append(pixel.r)
			data_array.append(row_array)
	else:
		data_array = bmp.pixel_2d_array

	U, S, Vh = np.linalg.svd(data_array, full_matrices=False)

	with open(f'encrypted/encrypted_{N}N_{bmp.file_name}' if name is None else f'encrypted/{name}', 'wb') as f:
		f.write(struct.pack('<Biii', bmp.info_header.bits_per_pixel, m, n, k))
		for i in range(m):
			for j in range(k):
				f.write(struct.pack('<f', U[i][j]))

		for i in range(k):
			f.write(struct.pack('<f', S[i]))

		for i in range(k):
			for j in range(n):
				f.write(struct.pack('<f', Vh[i][j]))

	if name:
		return f'encrypted/{name}'
	else:
		return f'encrypted/encrypted_{N}N_{bmp.file_name}'

def decrypt_bmp(path, name: str = None):
	with open(path, 'rb') as f:
		bits_per_px, m, n, k = struct.unpack('<Biii', f.read(13))

		U = np.zeros((m, k))
		for i in range(m):
			for j in range(k):
				U[i][j] = struct.unpack('<f', f.read(4))[0]

		S = np.zeros((k,))
		for i in range(k):
			S[i] = struct.unpack('<f', f.read(4))[0]

		Vh = np.zeros((k, n))
		for i in range(k):
			for j in range(n):
				Vh[i][j] = struct.unpack('<f', f.read(4))[0]

	decrypted = np.dot(U, np.dot(np.diag(S), Vh))
	header = None
	info = None
	additional_header = b'\x00\x00\x00\x00\xff\xff\xff\x00'
	if bits_per_px == 24:
		header = BMP_file_header(b'BM', 54 + m * n * 3 + (n % 4) * m, 0, 0, 54)
	else:
		header = BMP_file_header(b'BM', 62 + m * ((n + 7) // 8) + ((((n + 7) // 8) * 3) % 4) * m, 0, 0, 62)
	info = BMP_info_header(40, n, m, 1, bits_per_px, 0, header.file_size - header.pixel_data_offset, 0, 0, 0, 0)

	px_array = []

	for i in range(m):
		px_row = []
		for j in range(n):
			val = int(round(decrypted[i][j]))
			px = None
			if bits_per_px == 24:
				if val < 0:
					val = 0
				elif val > 255:
					val = 255
				px = Pixel(struct.pack('<BBB', val, val, val))
			else:
				if val < 0:
					val = 0
				elif val > 1:
					val = 1
				px = val
			
			px_row.append(px)
		
		px_array.append(px_row)

	bmp = BMP(header, info, additional_header, px_array)
	if name:
		bmp.save(f'decrypted/{name}')
	else:
		bmp.save(f'decrypted/{path.split('/')[-1]}.bmp')