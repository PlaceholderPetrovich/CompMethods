from bmp import BMP
from svd_compression import encrypt_bmp, decrypt_bmp


for k in ['', '_mono']:
	for i in range(1, 4):
		for j in [2, 4, 8]:
			bmp = BMP()
			bmp.read_bmp(f'images/{i}{k}.bmp')
			decrypt_bmp(encrypt_bmp(bmp, j), f'{j}N_{i}{k}.bmp')
			print(f'Image {i}{k}.bmp with N={j} done')
