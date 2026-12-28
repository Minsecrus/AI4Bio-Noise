"""Draw the H029 evidence comparison from compact result tables (Pillow)."""
from pathlib import Path
import os
import math
from PIL import Image, ImageDraw, ImageFont
from analyze import OUT, read

NAVY, MUTED, PALE = '#142F44', '#4C6476', '#DFE8EF'
GREEN, AMBER, BLUE = '#067366', '#A44B15', '#3662A1'
W, H = 1340, 1058
im = Image.new('RGB', (W*2, H*2), '#FFFFFF')
draw = ImageDraw.Draw(im)
fonts = Path(os.environ.get('WINDIR', r'C:\Windows'))/'Fonts'


def label(x, y, message, size=21, color=NAVY, bold=False, anchor='lm'):
    name = 'H029_BOLD' if bold else 'H029_FONT'
    font = ImageFont.truetype(os.environ.get(name, str(fonts/('msyhbd.ttc' if bold else 'msyh.ttc'))), size*2)
    draw.text((2*x, 2*y), message, fill=color, font=font, anchor=anchor)


def box(x, y, width, height, color):
    draw.rectangle((2*x, 2*y, 2*(x+width), 2*(y+height)), fill=color)


def line(x, y, u, v, fill=PALE, width=1):
    draw.line((2*x, 2*y, 2*u, 2*v), fill=fill, width=2*width)


label(60, 55, '旧表未列的跨家族关系，在 AlphaFold Kinome 中排第几？', 37, bold=True)
label(60, 113, 'OmniPath 历史对照　·　未取得 Gemini 筛除名单　·　档案更新早于 AFK 公开', 23, MUTED)
line(60, 154, 1280, 154)
label(60, 202, '01    同家族配对占多少', 27, bold=True)
box(898, 191, 20, 20, GREEN)
label(930, 201, '同家族', 20)
box(1068, 191, 20, 20, PALE)
label(1100, 201, '跨家族', 20)
record = read(OUT/'families.csv')[0]
for i, (tag, n, m) in enumerate([
        ('旧表未列的组合', int(record['same_family_pool']), int(record['cross_family_pool'])),
        ('新版增录的组合', int(record['same_added']), int(record['cross_added']))]):
    y = 265 + i*64
    label(60, y, tag)
    box(274, y-14, 647, 28, PALE)
    box(274, y-14, 647*n/(n+m), 28, GREEN)
    label(953, y, f'{n/(n+m):.1%}', 23, GREEN, True)
    label(1280, y, f'{n:,} / {n+m:,}', 21, MUTED, anchor='rm')
label(60, 393, f'仍有 {m} 条增录跨过家族边界。新增注释可能来自旧文献，也可能只指向间接作用。', 21, MUTED)
line(60, 434, 1280, 434)
label(60, 482, '02    有原文支持的七条跨家族增录', 27, bold=True)
label(1280, 482, '名次越小越靠前　·　横轴取对数', 20, MUTED, anchor='rm')
review = read(OUT/'reviewed.csv')
cases = [('A178', 'PLK1 / DNMT3A S393'), ('A117', 'IKKβ / TDP-43 S92'), ('A161', 'LIMK2 / NKX3.1 S185'),
         ('A102', 'PLK1 / YBX1 S176'), ('A080', 'GSK3β / DEK T67'), ('A070', 'PAK1 / RPA1 S135'),
         ('A079', 'RIOK1 / MYH9 S1943')]


def pos(v):
    return 504 + 723 * math.log(v)/math.log(372)


box(pos(1), 571, pos(10)-pos(1), 327, '#F0F5F9')
label((pos(1)+pos(10))/2, 545, '前十', 19, BLUE, True, anchor='mm')
for t in (1, 10, 25, 50, 100, 200, 372):
    line(pos(t), 571, pos(t), 898, '#B2C6D5' if t == 10 else PALE)
    label(pos(t), 545, str(t), 18, MUTED, anchor='mm')
for i, (idx, desc) in enumerate(cases):
    row, = [x for x in review if x['id'] == idx]
    rank = int(row['rank'])
    direct = row['evidence'] == 'direct'
    kind = '直接证据' if direct else '部分支持'
    color = GREEN if direct else AMBER
    y = 595 + 46*i + 5*(i >= 3)
    label(60, y, kind, 20, color, True)
    label(189, y, desc, 20)
    x = pos(rank)
    line(pos(1), y, x, y, color, 2)
    draw.ellipse((2*x-14, 2*y-14, 2*x+14, 2*y+14), fill=color)
    label(x+19, y, str(rank), 21, color, True)
line(60, 921, 1280, 921)
label(60, 961, '仅展示有 SIGNOR 来源的 19 条中可核到直接证据的 3 条和部分支持的 4 条。另 12 条未决。', 20, MUTED)
label(60, 1007, 'H029   /   OmniPath 两版存档、原始论文与 AFDB afk_1 人类校准概率排名（372 种激酶）', 18, MUTED)
im.resize((W, H), Image.Resampling.LANCZOS).save(OUT/'families.png', optimize=True)
