"""Run beside import_mode.py with python test_switching.py."""
import unittest
from import_mode import parse_mode, ModeError

def rule(body):
    text = "def wild_switching(wildcards, mode, threshold):\n"
    text += ''.join('    '+line+'\n' for line in body.splitlines())
    return text + "    return mode\nmode={'x':0,'wild_switching':wild_switching}"

class Tests(unittest.TestCase):
    def test_disabled(self):
        with self.assertRaises(ModeError): parse_mode(rule("mode['x']=1"))

    def test_rejected(self):
        for body in ["import os","print('no')","mode.clear()","mode = {}",
                     "wildcards[0]=1","threshold=0","mode['y']=0","mode['x'][0]=1",
                     "mode['wild_switching']=0","x=mode","x=wildcards.__class__",
                     "for i in []: pass","while True: pass","global x",
                     "if False: x=open('no')","return {}", "x=lambda: 1"]:
            with self.subTest(body=body), self.assertRaises(ModeError):
                parse_mode(rule(body), allowed_updates={'x'})

    def test_success(self):
        body = """a,b=1,2
if wildcards[-1] <= threshold and mode['x'] == 0:
    mode['x']=a
else:
    mode['x']=b"""
        for v,expected in [(0.008,1),(0.009,2)]:
            m=parse_mode(rule(body),allowed_updates={'x'})
            self.assertIs(m['wild_switching']([v],m,threshold=0.008),m)
            self.assertEqual(m['x'],expected)

    def test_rollback(self):
        for line in ["mode['y']=2","a=wildcards[-1]","a=unknown"]:
            m=parse_mode(rule("mode['x']=1\n"+line),allowed_updates={'x','y'})
            with self.assertRaises(ModeError): m['wild_switching']([],m,0)
            self.assertEqual(m['x'],0)
            self.assertNotIn('y',m)

    def test_copy(self):
        m=parse_mode(rule("mode['x']=wildcards"),allowed_updates={'x'})
        w=[1,2]
        m['wild_switching'](w,m,0)
        self.assertIsNot(m['x'],w)

if __name__ == '__main__': unittest.main()
