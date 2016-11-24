#!/usr/bin/env python

f='testresult.txt'
test_started = False
with open(f) as fd:
    deps = []
    for line in fd.readlines():
        if 'cd ../' in line: print line.strip()
        if '=====' in line: print line.strip()

        if 'cd ../' in line: deps.append(line.strip())
        
        if 'testing makefile' in line:
            if test_started:
                print len(deps)
                print len(set(deps))
                if len(deps) != len(set(deps)):
                    print 'ERROR: double dependency detected!'
                
            # next batch
            test_started = True
            deps=[]
            print '*'*25
            print line.strip()

print '*'*5+' result:'
print len(deps)
print len(set(deps))
if len(deps) != len(set(deps)):
    print 'ERROR: double dependency detected!'

                                
