"""Render the audit figure with Pillow. H031_FONT and H031_BOLD may override CJK fonts."""
from functools import lru_cache
import os
from PIL import Image, ImageDraw, ImageFont

from records import RESULTS, read

NAVY, TEXT, SUB = '#122F47', '#274965', '#50667B'
TEAL, AMBER = '#006D6A', '#AC4419'
LINE, PALE, LIGHT = '#D4DFE5', '#E4F4F0', '#F2F6F8'
s = 2
img = Image.new('RGB', (1600*s, 1236*s), 'white')
pen = ImageDraw.Draw(img)


@lru_cache(None)
def font(size, bold):
    path = (os.environ.get('H031_BOLD', 'C:/Windows/Fonts/msyhbd.ttc') if bold else
            os.environ.get('H031_FONT', 'C:/Windows/Fonts/msyh.ttc'))
    return ImageFont.truetype(path, size*s)


def text(x, y, value, size=25, color=TEXT, bold=False, anchor='lm'):
    pen.text((x*s, y*s), value, font=font(size, bold), fill=color, anchor=anchor)


def box(x1, y1, x2, y2, fill):
    pen.rectangle(tuple(t*s for t in (x1, y1, x2, y2)), fill=fill)


def line(x1, y1, x2, y2, fill=LINE, w=1):
    pen.line(tuple(t*s for t in (x1, y1, x2, y2)), fill, int(w*s))


def dot(x, y, c, r):
    pen.ellipse(tuple(t*s for t in (x-r, y-r, x+r, y+r)), fill=c, outline='white', width=2*s)


rows = read(RESULTS/'phospho.csv')
sites = read(RESULTS/'sites.csv')
rank = [q for q in read(RESULTS/'rankings.csv') if q['localization'] == 'assigned_min'
        and q['scores'] == 'any_wt' and q['modifications'] == 'all']
text(64, 48, 'H031     /     IKKβ     ×     TDP-43', 24, TEAL, True)
text(1534, 48, '公开材料复算      2026.12.28', 22, SUB, False, 'rm')
text(62, 115, '图 4D 中，S92 的 WT 鉴定分和定位值最低，却有直接实验支持', 44, NAVY, True)
text(64, 181, '25 条磷酸化记录中，16 条同时有 WT 鉴定分和数值定位。图中每个点代表一行，右上方四行为图 4D 所列。', 25)
text(65, 251, '原表标注位置的最低定位值（%）', 25, NAVY, True)
x = lambda value: 140 + (value-10)*10.4
y = lambda value: 620 - value*3.02
box(x(51.19), y(100)-12, x(85), y(87.8), PALE)
for val in [0, 25, 50, 75, 100]:
    line(x(10), y(val), x(85), y(val))
    text(x(10)-20, y(val), str(val), 21, SUB, False, 'rm')
for val in range(10, 90, 10):
    line(x(val), y(100), x(val), y(0))
    text(x(val), 650, str(val), 21, SUB, False, 'mm')
text(537, 692, 'IKKβ WT 鉴定分（IonScore）', 24, TEXT, False, 'mm')
coords = {'25': (907, 276), '26': (771, 385), '84': (661, 277), '87': (514, 401)}
for q in rows:
    if q['assigned_min'] and q['wt']:
        a, b = x(float(q['wt'])), y(float(q['assigned_min']))
        if q['row'] not in coords:
            dot(a, b, '#879CAC', 7)
            continue
        h, j = coords[q['row']]
        col = AMBER if q['row'] == '87' else TEAL
        line(a, b, h, j+(16 if j < b else -16), col, 1.5)
        text(h, j, q['assigned'].replace('|', ' + '), 24, col, True, 'mm')
        dot(a, b, col, 6 if q['row'] in ('25', '26') else 9)
box(994, 240, 1536, 706, LIGHT)
text(1025, 287, '按 WT 鉴定分从高到低排', 29, NAVY, True)
text(1025, 338, '定位要求', 22, SUB)
text(1502, 338, 'S92 名次 / 入选行数', 22, SUB, False, 'rm')
for i, q in enumerate(rank[:3]):
    yy = 396+i*72
    line(1025, yy-36, 1502, yy-36)
    text(1025, yy, ['不限', '至少 75%', '至少 90%'][i], 26)
    pos = q['s92_position'] or '未入选'
    text(1502, yy, pos+'  /  '+q['n'], 31, AMBER if i == 2 else NAVY, True, 'rm')
text(1025, 609, '初始 20 行包括缺少数值定位的 4 行。', 22, TEXT)
text(1025, 655, '定位值衡量位置归属，不能判定催化酶。', 22, TEXT)
line(64, 751, 1536, 751, LINE, 2)
text(64, 804, '同一篇论文，审稿记录里的区别在数据库中还看得到吗？', 34, NAVY, True)
for x0, msg in zip([84, 285, 762, 1120], ['位点', '体外检测 · 审稿 PDF 第 15–16 页', '发表版图 7L', 'SIGNOR 直接关系字段']):
    text(x0, 867, msg, 23, SUB, True)
for i, row in enumerate(sites[:3]):
    yy = 931 + i*70
    box(64, yy-32, 1536, yy+32, PALE if i == 1 else LIGHT)
    text(84, yy, row['site'], 28, NAVY, True)
    text(285, yy, ['作者称与 S180 结果相似', '支持片段上的直接作用', '作者报告未检出'][i],
         26, TEAL if i == 1 else TEXT, i == 1)
    text(762, yy, '展示 pS92' if row['final_7L'] == '1' else '未展示该位点', 25)
    text(1120, yy, 't     '+row['signor'] if row['direct'] == 't' else '未见该配对', 25, NAVY, True)
text(64, 1150, '未检出仍受检测灵敏度限制。SIGNOR 按机制标注直接关系，字段相同不能保证各位点有同等实验支持。', 23)
text(64, 1195, '来源    Iguchi 等，J Cell Biol 2024，图 4D、图 7L、Data S1、审稿往返    /    SIGNOR 条目及编目手册', 21, SUB)
img.resize((1600, 1236), Image.Resampling.LANCZOS).save(RESULTS/'evidence.png')
