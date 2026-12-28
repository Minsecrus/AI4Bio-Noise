"""Render the H030 retrospective comparisons from the small result tables."""
from functools import lru_cache
import os

from PIL import Image, ImageDraw, ImageFont

from common import HERE, read

RES = HERE/'results'
NAVY, BODY, MUTED = '#142E44', '#355065', '#526A7C'
BLUE, ORANGE = '#076580', '#B65223'
LIGHT, GRID = '#ECF2F6', '#D1DFE6'
s = 2
img = Image.new('RGB', (1560*s, 1110*s), 'white')
draw = ImageDraw.Draw(img)


@lru_cache(None)
def font(size, bold):
    path = (os.environ.get('H030_BOLD', 'C:/Windows/Fonts/msyhbd.ttc') if bold else
            os.environ.get('H030_FONT', 'C:/Windows/Fonts/msyh.ttc'))
    return ImageFont.truetype(path, size*s)


def label(x, y, text, size, color=BODY, bold=False, align='lm'):
    draw.text((s*x, s*y), text, fill=color, font=font(size, bold), anchor=align)


def rect(x, y, w, h, color):
    draw.rectangle([x*s, y*s, (x+w)*s, (y+h)*s], fill=color)


def dot(x, y, color):
    draw.ellipse(((x-10)*s, (y-10)*s, (x+10)*s, (y+10)*s), fill=color)


def xpos(rank):
    return 485 + (int(rank)-1)*945/371


pairs = [x for x in read(RES/'pairs.csv') if x['role'] == 'added']
data = [x for x in read(RES/'coverage.csv') if x['cutoff'] == '10']
label(62, 51, 'H030     /     ALPHAFOLD KINOME                                     2026.12.28', 22, BLUE, True)
label(60, 118, '三个位置都找到了旧激酶，新增的三种只找到一种', 48, NAVY, True)
label(62, 183, '以每个位点的前十名为限。横轴是 372 种激酶中的名次，越左越靠前。', 27)
dot(495, 246, BLUE)
label(520, 246, 'AFK 公开图谱名次', 24, BLUE, True)
rect(849, 236, 19, 19, ORANGE)
label(883, 246, '按各激酶自身在全部 S 位点的分位重排', 24, ORANGE, True)
rect(xpos(1)-5, 288, xpos(10)-xpos(1)+10, 295, '#E0F3F5')
for r in [1, 100, 200, 300, 372]:
    x = xpos(r)
    rect(x, 288, 0.7, 295, GRID)
    label(x, 609, str(r), 23, MUTED, align='mm')
for j, (q, names) in enumerate(zip(pairs, [('PLK1', 'DNMT3A  S393'), ('IKKβ', 'TDP-43  S92'),
                                           ('LIMK2', 'NKX3.1  S185')], strict=True)):
    y = 338 + j*98
    label(62, y, names[0], 32, NAVY, True)
    label(207, y, names[1], 25)
    a, b = xpos(q['last']), xpos(q['rescaled_last'])
    rect(min(a, b), y-1.5, abs(b-a), 3, '#96AEBB')
    dot(a, y, BLUE)
    rect(b-9, y-9, 18, 18, ORANGE)
    for x, num, color, left in [(a, q['last'], BLUE, a < b), (b, q['rescaled_last'], ORANGE, a > b)]:
        label(x + (-20 if left else 20), y-1, num, 29, color, True, 'rm' if left else 'lm')
label(62, 609, '浅蓝区为原名次前十', 22, MUTED)
rect(62, 655, 1436, 2, GRID)
label(62, 714, '扩大到有跨家族增录的位点，前十里能找到谁？', 35, NAVY, True)
label(62, 770, '下表沿用 AFK 原名次。以位点为单位，每行四类互斥。', 24)
cols = [625, 862, 1108, 1355]
for x, title in zip(cols, ['新旧都进', '仅旧关系', '仅增录关系', '两边都没进'], strict=True):
    label(x, 826, title, 25, BODY, True, 'mm')
for j, (key, text) in enumerate([('all', '可评分的 70 个位点'), ('one_each', '其中新旧各一条的 34 个位点')]):
    q, = [x for x in data if x['group'] == key]
    y = 888 + j*67
    label(62, y, text, 25, NAVY, True)
    for x, k in zip(cols, ['both', 'only_old', 'only_added', 'neither'], strict=True):
        rect(x-110, y-28, 220, 56, {'only_old': '#D9EEF2', 'only_added': '#FBEDE2'}.get(k, LIGHT))
        label(x, y, q[k], 31, {'only_old': BLUE, 'only_added': ORANGE}.get(k, NAVY), True, 'mm')
label(62, 1029, '按历史 OmniPath 注释与 AFDB 人类图谱复算。增录仅限跨家族项。分位重排用于检查分数尺度。', 22, MUTED)
label(62, 1070, '三例均有原论文直接证据，审核身份未知。70 个位点中的其余关系没有全部经过逐项验证。', 22, MUTED)
img.resize((1560, 1110), Image.Resampling.LANCZOS).save(RES/'cases.png')
