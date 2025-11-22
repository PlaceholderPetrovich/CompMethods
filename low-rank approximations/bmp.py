import struct
import os
import numpy as np
from dataclasses import dataclass


@dataclass
class BMP_file_header:
	signature: bytes
	file_size: int
	reserved1: int
	reserved2: int
	pixel_data_offset: int

	format: str = '<2sIHHI'

	def pack(self):
		return struct.pack(
			self.format,
			self.signature,
			self.file_size,
			self.reserved1,
			self.reserved2,
			self.pixel_data_offset
		)

@dataclass
class BMP_info_header:
	header_size: int
	width: int
	height: int
	planes: int
	bits_per_pixel: int
	compression: int
	image_size: int
	x_pixels_per_m: int
	y_pixels_per_m: int
	colors_used: int
	important_colors: int

	format: str = '<IiiHHIIiiII'

	def pack(self):
		return struct.pack(
			self.format,
			self.header_size,
			self.width,
			self.height,
			self.planes,
			self.bits_per_pixel,
			self.compression,
			self.image_size,
			self.x_pixels_per_m,
			self.y_pixels_per_m,
			self.colors_used,
			self.important_colors
		)

@dataclass
class Pixel:
	r: int
	g: int
	b: int

	fromat: str = '<BBB'

	def __init__(self, bytes):
		self.b = bytes[0]
		self.g = bytes[1]
		self.r = bytes[2]

	def pack(self):
		return struct.pack(
			self.fromat,
			self.b,
			self.g,
			self.r
		)

class BMP:
	def __init__(self, file_header=None, info_header=None, additional_header=None, pixel_2d_array=None):
		self.file_header = file_header
		self.info_header = info_header
		self.pixel_2d_array = pixel_2d_array
		if additional_header is not None:
			self.additional_header = additional_header
		if info_header is not None:
			self.right_padding = self.info_header.width % 4
			if self.info_header.bits_per_pixel == 1:
				self.right_padding = (self.info_header.width + 7) // 8 % 4
				self.right_padding = (4 - self.right_padding) % 4

	def read_bmp(self, path):
		self.file_name = path.split('/')[-1][:-4]
		with open(path, 'rb') as f:
			file_header = f.read(14)
			self._get_file_header(file_header)

			info_header = f.read(40)
			self._get_info_header(info_header)

			self.additional_header = f.read(self.file_header.pixel_data_offset - 54)

			self.pixel_2d_array = []

			self.right_padding = self.info_header.width % 4
			if self.info_header.bits_per_pixel == 1:
				self.right_padding = (self.info_header.width + 7) // 8 % 4
				self.right_padding = (4 - self.right_padding) % 4

			for _ in range(self.info_header.height):
				pixel_y_array = []
				for __ in range(self.info_header.width if self.info_header.bits_per_pixel == 24 else (self.info_header.width + 7) // 8):
					if self.info_header.bits_per_pixel == 24:
						pixel_y_array.append(Pixel(f.read(3)))
					elif self.info_header.bits_per_pixel == 1:
						cur_byte = struct.unpack('<B', f.read(1))[0]
						for i in range(8):
							if len(pixel_y_array) < self.info_header.width:
								pixel_y_array.append((cur_byte >> (7 - i)) & 1)
					else:
						raise ValueError('Unsupported bits per pixel')
				self.pixel_2d_array.append(pixel_y_array)
				f.seek(self.right_padding, os.SEEK_CUR)

	def _get_file_header(self, header_bytes):
		self.file_header = BMP_file_header(
			header_bytes[0:2],
			struct.unpack('<I', header_bytes[2:6])[0],
			struct.unpack('<H', header_bytes[6:8])[0],
			struct.unpack('<H', header_bytes[8:10])[0],
			struct.unpack('<I', header_bytes[10:14])[0]
		)

	def _get_info_header(self, header_bytes):
		self.info_header = BMP_info_header(
			struct.unpack('<I', header_bytes[0:4])[0],
			struct.unpack('<i', header_bytes[4:8])[0],
			struct.unpack('<i', header_bytes[8:12])[0],
			struct.unpack('<H', header_bytes[12:14])[0],
			struct.unpack('<H', header_bytes[14:16])[0],
			struct.unpack('<I', header_bytes[16:20])[0],
			struct.unpack('<I', header_bytes[20:24])[0],
			struct.unpack('<i', header_bytes[24:28])[0],
			struct.unpack('<i', header_bytes[28:32])[0],
			struct.unpack('<I', header_bytes[32:36])[0],
			struct.unpack('<I', header_bytes[36:40])[0]
		)

	def save(self, name):
		with open(name, 'wb') as f:
			f.write(self.file_header.pack())
			f.write(self.info_header.pack())
			if self.file_header.pixel_data_offset - 54:
				f.write(self.additional_header)

			for y in range(self.info_header.height):
				for x in range(self.info_header.width if self.info_header.bits_per_pixel == 24 else (self.info_header.width + 7) // 8):
					if self.info_header.bits_per_pixel == 24:
						f.write(self.pixel_2d_array[y][x].pack())
					else:
						pixel_bits = 0
						for bit in range(8):
							if x * 8 + bit < self.info_header.width:
								pixel_bits <<= 1
								pixel_bits += self.pixel_2d_array[y][x * 8 + bit]
							else:
								pixel_bits <<= x * 8 + 8 - self.info_header.width
								break
						f.write(struct.pack('<B', pixel_bits))

				f.write(b'\x00' * self.right_padding)
