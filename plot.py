"""Render the breadth contrast from effects.csv without a plotting dependency."""
import csv
rows=list(csv.DictReader(open('effects.csv')))
labels=['Primary estimate','Five-anchor agreement','Additional block adjustment','Equal mapped depth','First half','Second half','Mixed strand only','Reordered only']
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="860" height="420" viewBox="0 0 860 420"><rect width="860" height="420" fill="#faf9f5"/><g font-family="sans-serif" fill="#183445">']
def label(x,y,s,size=15,weight=400):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}">{s}</text>')
def scale(z):return 444+900*float(z)
label(22,32,'Difference in number of stages with detectable RNA',23,700)
label(22,57,'Rearranged minus collinear chromosomes   /   Adjusted estimates and 95% intervals',15)
for k in [-.2,-.1,0,.1,.2,.3]:
    x=scale(k)
    color='#3e5261' if k==0 else '#d8dddb'
    svg.append(f'<path d="M{x} 80 V365" stroke="{color}"/>')
    label(x-12,385,f'{k:.1f}',13)
for i,(name,j) in enumerate(zip(labels,[0,11,12,8,9,10,13,14])):
    r=rows[j]
    y=100+35*i
    x,a,b=[scale(r[t]) for t in ('adjusted','lo95','hi95')]
    label(22,y+5,name,15,700 if i==0 else 400)
    svg.append(f'<path d="M{a} {y} H{b}" stroke="#12766e" stroke-width="3"/><circle cx="{x}" cy="{y}" r="6" fill="#12766e"/>')
    label(768,y+5,format(float(r['adjusted']),'+.3f'))
label(22,405,'Intervals describe variation across germline scaffolds within these six libraries.',13)
open('breadth.svg','w').write(''.join(svg)+'</g></svg>\n')
