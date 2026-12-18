import json, sys
def flat(o,p=''):
    if isinstance(o,dict):
        for k,v in o.items(): yield from flat(v,f'{p}.{k}' if p else k)
    elif isinstance(o,list) and o and isinstance(o[0],(dict,list)):
        for i,v in enumerate(o): yield from flat(v,f'{p}[{i}]')
    else: yield p,o
old=dict(flat(json.load(open(sys.argv[1])))); new=dict(flat(json.load(open(sys.argv[2]))))
pre=sys.argv[3] if len(sys.argv)>3 else ''
for k in old:
    if k.startswith(pre): print(f'{k} | {old[k]} -> {new.get(k)}')
