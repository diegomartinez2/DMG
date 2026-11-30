from PIL import Image, ImageDraw, ImageOps
import arcade


def build_directional_textures(diameter: int = 26) -> dict[tuple[int, int], arcade.Texture]:
    """
    Genera 2 orientaciones base (eje X positivo y eje Y positivo) y obtiene
    las 2 opuestas mediante espejo horizontal con Pillow.
    """
    def make_base(accent_x_offset: int, accent_y_offset: int) -> Image.Image:
        img = Image.new("RGBA", (diameter, diameter), (0, 0, 0, 0))
        draw = ImageDraw.Draw(img)
        # Cuerpo base
        draw.ellipse([1, 1, diameter - 2, diameter - 2], fill=(220, 55, 65, 255), outline=(255, 235, 235, 255), width=2)
        # Marca direccional para ver claramente hacia dónde apunta
        cx = diameter // 2 + accent_x_offset
        cy = diameter // 2 + accent_y_offset
        r = 4
        draw.ellipse([cx - r, cy - r, cx + r, cy + r], fill=(255, 230, 90, 255))
        return img

    # Base 1: dirección (+1, 0) -> abajo-derecha en pantalla
    base_xp = make_base(accent_x_offset=5, accent_y_offset=3)
    # Espejo horizontal -> dirección (-1, 0) -> abajo-izquierda en pantalla
    base_xm = ImageOps.mirror(base_xp)

    # Base 2: dirección (0, +1) -> abajo-izquierda en pantalla
    base_yp = make_base(accent_x_offset=-5, accent_y_offset=3)
    # Espejo horizontal -> dirección (0, -1) -> arriba-derecha en pantalla
    base_ym = ImageOps.mirror(base_yp)

    return {
        (1, 0): arcade.Texture(image=base_xp),
        (-1, 0): arcade.Texture(image=base_xm),
        (0, 1): arcade.Texture(image=base_yp),
        (0, -1): arcade.Texture(image=base_ym),
    }
