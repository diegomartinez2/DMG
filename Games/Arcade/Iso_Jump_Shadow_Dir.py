#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  Iso_Jump_Shadow_Dir.py
#  Salto isométrico con curva seno, sombra en Z y orientación por espejo en Arcade v3.x.
#

import math
import arcade
from PIL import Image, ImageDraw, ImageOps

SCREEN_WIDTH = 800
SCREEN_HEIGHT = 600
SCREEN_TITLE = "Isometría - Salto, Sombra y Orientación (Q, A, O, P + ESPACIO)"

GRID_SIZE = 8
TILE_W = 64
TILE_H = 32
BLOCK_HEIGHT = 40

BLOCK_GX = 4
BLOCK_GY = 4

JUMP_DURATION = 0.42
JUMP_PEAK_EXTRA = 28.0
MAX_STEP_UP = BLOCK_HEIGHT
STEP_Z = 40.0  # Altura de un solo escalón; no se permite subir >= 2 * STEP_Z de golpe

# Mapa de elevaciones: (gx, gy) -> altura Z en píxeles
ELEVATION_MAP: dict[tuple[int, int], float] = {
    (4, 4): STEP_Z * 1,       # Primer bloque: 1 escalón (40 px)
    (3, 4): STEP_Z * 2,       # Segundo bloque: 2 escalones (80 px)
}

def make_tile_texture(width: int, height: int, fill_rgba, border_rgba) -> arcade.Texture:
    """Genera en memoria la textura de un rombo isométrico."""
    img = Image.new("RGBA", (width, height), (0, 0, 0, 0))
    draw = ImageDraw.Draw(img)
    diamond = [
        (width // 2, 0),
        (width - 1, height // 2),
        (width // 2, height - 1),
        (0, height // 2),
    ]
    draw.polygon(diamond, fill=fill_rgba, outline=border_rgba)
    return arcade.Texture(image=img)


def make_elevated_block_texture(width: int, height: int, z_h: int) -> arcade.Texture:
    """Genera en memoria un bloque isométrico elevado con altura z_h."""
    total_h = height + z_h
    img = Image.new("RGBA", (width, total_h), (0, 0, 0, 0))
    draw = ImageDraw.Draw(img)

    half_w = width // 2
    half_h = height // 2

    top_pt = (half_w, 0)
    right_pt = (width - 1, half_h)
    bottom_pt = (half_w, height - 1)
    left_pt = (0, half_h)

    left_bot = (left_pt[0], min(total_h - 1, left_pt[1] + z_h))
    bottom_bot = (bottom_pt[0], min(total_h - 1, bottom_pt[1] + z_h))
    right_bot = (right_pt[0], min(total_h - 1, right_pt[1] + z_h))

    draw.polygon([left_pt, bottom_pt, bottom_bot, left_bot], fill=(75, 92, 112, 255), outline=(30, 38, 48, 255))
    draw.polygon([bottom_pt, right_pt, right_bot, bottom_bot], fill=(98, 120, 145, 255), outline=(30, 38, 48, 255))
    draw.polygon([top_pt, right_pt, bottom_pt, left_pt], fill=(135, 165, 198, 255), outline=(220, 232, 245, 255))

    return arcade.Texture(image=img)


def make_shadow_texture(width: int, height: int) -> arcade.Texture:
    """Genera en memoria una elipse oscura semitransparente para la sombra."""
    img = Image.new("RGBA", (width, height), (0, 0, 0, 0))
    draw = ImageDraw.Draw(img)
    draw.ellipse([0, 0, width - 1, height - 1], fill=(10, 14, 20, 130))
    return arcade.Texture(image=img)


def build_directional_textures(diameter: int = 26) -> dict[tuple[int, int], arcade.Texture]:
    """
    Crea 2 texturas base diferenciadas en altura/forma y genera las 2 opuestas
    mediante espejo horizontal con Pillow.
    """
    def make_base(dx_sign: int, dy_sign: int, y_shift: int) -> Image.Image:
        img = Image.new("RGBA", (diameter, diameter), (0, 0, 0, 0))
        draw = ImageDraw.Draw(img)

        # Cuerpo base
        draw.ellipse(
            [1, 1, diameter - 2, diameter - 2],
            fill=(220, 55, 65, 255),
            outline=(255, 235, 235, 255),
            width=2,
        )

        # Puntero triangular orientado para distinguir eje X y eje Y sin solaparse
        cx = diameter // 2 + dx_sign * 6
        cy = diameter // 2 + y_shift
        tip = (cx + dx_sign * 4, cy + dy_sign * 3)
        wing1 = (cx - dx_sign * 3, cy - 4)
        wing2 = (cx - dx_sign * 3, cy + 4)
        draw.polygon([tip, wing1, wing2], fill=(255, 230, 90, 255))
        return img

    # Base para 'P' (0, -1): puntero hacia la derecha y ligeramente abajo
    base_xp = make_base(dx_sign=1, dy_sign=1, y_shift=2)
    # Espejo horizontal para 'A' (-1, 0): puntero hacia la izquierda
    base_xm = ImageOps.mirror(base_xp)

    # Base para 'O' (0, +1): puntero hacia abajo-izquierda, desplazado arriba en Y
    base_yp = make_base(dx_sign=-1, dy_sign=1, y_shift=-3)
    # Espejo horizontal para 'Q' (+1, 0): puntero hacia abajo-derecha, desplazado arriba en Y
    base_ym = ImageOps.mirror(base_yp)

    return {
        (1, 0): arcade.Texture(image=base_ym),
        (-1, 0): arcade.Texture(image=base_xm),
        (0, 1): arcade.Texture(image=base_yp),
        (0, -1): arcade.Texture(image=base_xp),
    }


class IsometricJumpShadowDirWindow(arcade.Window):
    def __init__(self):
        super().__init__(SCREEN_WIDTH, SCREEN_HEIGHT, SCREEN_TITLE)
        self.background_color = arcade.color.DARK_SLATE_GRAY

        self.origin_x = SCREEN_WIDTH // 2
        self.origin_y = 130

        self.start_gx = 5.0
        self.start_gy = 4.0
        self.gx = self.start_gx
        self.gy = self.start_gy
        self.z_ground = self.cell_elevation(self.gx, self.gy)
        self.z_current = self.z_ground
        self.last_dir = (-1, 0)
        self.game_over = False


        self.block_textures: dict[float, arcade.Texture] = {}
        self.block_entries: list[tuple[int, float, arcade.Sprite]] = []

        for (bgx, bgy), bz in ELEVATION_MAP.items():
            if bz not in self.block_textures:
                self.block_textures[bz] = make_elevated_block_texture(TILE_W, TILE_H, int(bz))

            bx, by = self.grid_to_screen(bgx, bgy)
            sprite = arcade.Sprite(self.block_textures[bz])
            sprite.center_x = bx
            sprite.center_y = by + (bz / 2.0)

            depth = bgx + bgy
            self.block_entries.append((depth, bz, sprite))

        self.jump_data = None
        self.status_msg = "Listo: usa Q/A/O/P para orientar/mover y ESPACIO para saltar."

        self.tile_texture = make_tile_texture(
            TILE_W, TILE_H,
            fill_rgba=(45, 58, 70, 220),
            border_rgba=(160, 175, 190, 255),
        )
        self.block_texture = make_elevated_block_texture(TILE_W, TILE_H, BLOCK_HEIGHT)
        self.shadow_texture = make_shadow_texture(26, 13)
        self.dir_textures = build_directional_textures(26)

        # Suelo base
        self.floor_list = arcade.SpriteList()
        for gx in range(GRID_SIZE):
            for gy in range(GRID_SIZE):
                sx, sy = self.grid_to_screen(gx, gy)
                sprite = arcade.Sprite(self.tile_texture)
                sprite.center_x = sx
                sprite.center_y = sy
                self.floor_list.append(sprite)

        # Bloque elevado
        bx, by = self.grid_to_screen(BLOCK_GX, BLOCK_GY)
        self.block_sprite = arcade.Sprite(self.block_texture)
        self.block_sprite.center_x = bx
        self.block_sprite.center_y = by + (BLOCK_HEIGHT / 2.0)

        # Sombra y esfera direccional
        self.shadow_sprite = arcade.Sprite(self.shadow_texture)
        self.sphere_sprite = arcade.Sprite(self.dir_textures[self.last_dir])
        self.render_order = arcade.SpriteList()

        self.sync_visuals()
        self.rebuild_render_order()

    def cell_elevation(self, gx: float, gy: float) -> float:
        """Devuelve la altura Z de apoyo en la casilla (gx, gy), o 0.0 si es suelo base."""
        key = (int(round(gx)), int(round(gy)))
        return ELEVATION_MAP.get(key, 0.0)

    def grid_to_screen(self, gx: float, gy: float, z_height: float = 0.0):
        """Convierte coordenadas lógicas (gx, gy) y altura z a coordenadas de pantalla."""
        sx = self.origin_x + (gx - gy) * (TILE_W // 2)
        sy = self.origin_y + (gx + gy) * (TILE_H // 2) + z_height
        return sx, sy

    def sync_orientation_texture(self):
        """Aplica la textura correspondiente a la orientación actual."""
        self.sphere_sprite.texture = self.dir_textures[self.last_dir]

    def sync_visuals(self):
        """Actualiza la sombra en z_ground y la esfera en z_current."""
        sh_x, sh_y = self.grid_to_screen(self.gx, self.gy, z_height=self.z_ground)
        self.shadow_sprite.center_x = sh_x
        self.shadow_sprite.center_y = sh_y

        air_height = max(0.0, self.z_current - self.z_ground)
        scale_factor = max(0.55, 1.0 - (air_height / 140.0))
        self.shadow_sprite.scale = scale_factor
        self.shadow_sprite.alpha = int(max(65, 165 - air_height * 1.4))

        if self.game_over:
            sp_x, sp_y = self.grid_to_screen(self.gx, self.gy, z_height=self.z_current + 5.0)
            self.sphere_sprite.center_x = sp_x
            self.sphere_sprite.center_y = sp_y
        else:
            sp_x, sp_y = self.grid_to_screen(self.gx, self.gy, z_height=self.z_current + 10.0)
            self.sphere_sprite.center_x = sp_x
            self.sphere_sprite.center_y = sp_y


    def rebuild_render_order(self):
        """
        Ordena bloques, sombra y esfera de atrás hacia adelante (mayor depth primero).
        La sombra siempre va justo antes que la esfera; si la esfera supera la cima
        de un bloque, se dibuja después de ese bloque para verse encima de él.
        """
        self.render_order.clear()
        sphere_depth = self.gx + self.gy

        # Construimos entradas: (depth, sub_order, sprite)
        # sub_order mayor se dibuja antes dentro de la misma profundidad
        entries: list[tuple[float, int, arcade.Sprite]] = []

        for b_depth, bz, b_sprite in self.block_entries:
            # Si la esfera está por encima de este bloque y cerca/encima de su profundidad,
            # le damos un sub_order menor o lo insertamos tras el bloque.
            entries.append((float(b_depth), 1, b_sprite))

        entries.append((sphere_depth, 0, self.shadow_sprite))
        entries.append((sphere_depth - 0.01, 0, self.sphere_sprite))

        # Ordenamos de mayor a menor profundidad (atrás -> adelante)
        entries.sort(key=lambda item: item[0], reverse=True)

        # Si la esfera está por encima de algún bloque (z_current >= bz - 0.5),
        # movemos esfera y sombra después de ese bloque en la lista final.
        ordered_sprites = [spr for _, _, spr in entries]

        elevated_blocks = [
            b_sprite for _, bz, b_sprite in self.block_entries
            if self.z_current >= bz - 0.5
        ]
        if elevated_blocks:
            # Quitamos sombra y esfera de su posición original y las colocamos tras el último bloque elevado
            ordered_sprites = [
            s for s in ordered_sprites
                if s is not self.shadow_sprite and s is not self.sphere_sprite
            ]
            last_idx = max(ordered_sprites.index(blk) for blk in elevated_blocks)
            ordered_sprites.insert(last_idx + 1, self.shadow_sprite)
            ordered_sprites.insert(last_idx + 2, self.sphere_sprite)

        for spr in ordered_sprites:
                self.render_order.append(spr)

    def try_start_jump(self):
        """Inicia un salto de 1 casilla en la última dirección pulsada si es válido."""
        if self.jump_data is not None:
            return

        dx, dy = self.last_dir
        start_gx, start_gy = self.gx, self.gy
        end_gx, end_gy = start_gx + dx, start_gy + dy
        z_start = self.cell_elevation(start_gx, start_gy)
        z_end = self.cell_elevation(end_gx, end_gy)
        delta_z = z_end - z_start

        # Solo se permite subir como máximo un escalón (STEP_Z) por salto
        if not (0 <= end_gx < GRID_SIZE and 0 <= end_gy < GRID_SIZE):
            self.status_msg = "Fuera del tablero: no puedes saltar ahí."
            return

        z_start = self.cell_elevation(start_gx, start_gy)
        z_end = self.cell_elevation(end_gx, end_gy)
        delta_z = z_end - z_start

        if delta_z > STEP_Z + 1e-6:
            self.status_msg = (
                f"Desnivel demasiado alto ({int(delta_z)} px > {int(STEP_Z)} px): "
                "solo puedes subir una altura cada vez."
            )
            return

        amp = JUMP_PEAK_EXTRA + max(0.0, delta_z)
        lethal_fall = delta_z < -(STEP_Z + 1e-6)


        z_start = self.cell_elevation(start_gx, start_gy)
        z_end = self.cell_elevation(end_gx, end_gy)

        if z_end - z_start > MAX_STEP_UP:
            self.status_msg = "Demasiado alto para saltar de una vez."
            return
#        if z_end - z_start < -MAX_STEP_UP:
#            self.status_msg = "Demasiado alto para saltar de una vez."
#            return

        delta_z = z_end - z_start
        amp = JUMP_PEAK_EXTRA + max(0.0, delta_z)

        lethal_fall = delta_z < -(STEP_Z + 1e-6)

        if lethal_fall:
            tipo = "CAÍDA MORTAL"
        elif delta_z > 0:
            tipo = "SUBIDA"
        elif delta_z < 0:
            tipo = "BAJADA"
        else:
            tipo = "MISMA ALTURA"

        self.status_msg = f"Saltando ({tipo}) dir {self.last_dir}: Z {int(z_start)} -> {int(z_end)}"
        self.jump_data = {
            "elapsed": 0.0,
            "duration": JUMP_DURATION,
            "start_gx": start_gx,
            "start_gy": start_gy,
            "end_gx": end_gx,
            "end_gy": end_gy,
            "z_start": z_start,
            "z_end": z_end,
            "amp": amp,
            "lethal": lethal_fall,
        }


    def on_key_press(self, symbol: int, modifiers: int):
        if self.game_over:
            if symbol == arcade.key.R:
                self.game_over = False
                self.sphere_sprite.color = (255, 255, 255)
                self.sphere_sprite.scale_x = 1.0
                self.sphere_sprite.scale_y = 1.0

                self.jump_data = None
                self.gx = self.start_gx
                self.gy = self.start_gy
                self.z_ground = self.cell_elevation(self.gx, self.gy)
                self.z_current = self.z_ground
                self.last_dir = (-1, 0)
                self.sync_orientation_texture()
                self.sync_visuals()
                self.rebuild_render_order()
                self.status_msg = "Partida reiniciada: usa Q/A/O/P y ESPACIO."
            return

        """Orienta/mueve con Q/A/O/P y salta con ESPACIO."""
        if symbol == arcade.key.SPACE:
            self.try_start_jump()
            return

        if self.jump_data is not None:
            return

        dx, dy = 0, 0
        if symbol == arcade.key.Q:
            dx = 1
        elif symbol == arcade.key.A:
            dx = -1
        elif symbol == arcade.key.O:
            dy = 1
        elif symbol == arcade.key.P:
            dy = -1
        else:
            return

        self.last_dir = (dx, dy)
        self.sync_orientation_texture()

        new_gx = self.gx + dx
        new_gy = self.gy + dy

        if not (0 <= new_gx < GRID_SIZE and 0 <= new_gy < GRID_SIZE):
            self.status_msg = f"Orientado {self.last_dir} (borde del tablero)."
            return

        target_z = self.cell_elevation(new_gx, new_gy)
        if target_z > self.z_current:
            self.status_msg = f"Orientado {self.last_dir} hacia bloque en ({new_gx}, {new_gy}): pulsa ESPACIO."
            return

        self.gx = new_gx
        self.gy = new_gy
        self.z_ground = target_z
        self.z_current = target_z
        self.status_msg = f"Dir {self.last_dir} | Pos ({int(self.gx)}, {int(self.gy)}) | Z={int(self.z_current)}"
        self.sync_visuals()
        self.rebuild_render_order()

    def on_update(self, delta_time: float):
        if self.jump_data is None:
            return

        jd = self.jump_data
        jd["elapsed"] += min(delta_time, 0.05)
        u = min(1.0, jd["elapsed"] / jd["duration"])

        self.gx = jd["start_gx"] + (jd["end_gx"] - jd["start_gx"]) * u
        self.gy = jd["start_gy"] + (jd["end_gy"] - jd["start_gy"]) * u

        self.z_ground = jd["z_start"] + (jd["z_end"] - jd["z_start"]) * u
        arc_z = jd["amp"] * math.sin(math.pi * u)
        self.z_current = self.z_ground + arc_z

        if u >= 1.0:
            self.gx = float(jd["end_gx"])
            self.gy = float(jd["end_gy"])
            self.z_ground = jd["z_end"]
            self.z_current = jd["z_end"]
            was_lethal = jd["lethal"]
            self.jump_data = None

            if was_lethal:
                self.game_over = True
                # Efecto de impacto: aplastada contra el suelo y teñida
                self.sphere_sprite.color = (110, 35, 45)
                self.sphere_sprite.scale_x = 1.35
                self.sphere_sprite.scale_y = 0.55
                # Bajarla un poco en Y para que quede pegada a la cota de aterrizaje
                _, sy = self.grid_to_screen(self.gx, self.gy, z_height=self.z_current + 5.0)
                self.sphere_sprite.center_y = sy
                self.status_msg = (
                    f"¡Has caído más de un nivel (Z={int(self.z_current)})! "
                    "GAME OVER — Pulsa [R] para reiniciar."
                )
            else:
                self.status_msg = f"Aterrizaje en ({int(self.gx)}, {int(self.gy)}) | Z={int(self.z_current)}"

        self.sync_visuals()
        self.rebuild_render_order()

    def on_draw(self):
        self.clear()
        self.floor_list.draw()
        self.render_order.draw()

        text_color = arcade.color.SALMON if self.game_over else arcade.color.LIGHT_GRAY
        arcade.draw_text(
        f"[Q/A/O/P] Orientar/Mover   [ESPACIO] Saltar   |   {self.status_msg}",
        16, SCREEN_HEIGHT - 32, text_color, 13
        )

def main():
    window = IsometricJumpShadowDirWindow()
    arcade.run()


if __name__ == "__main__":
    main()
