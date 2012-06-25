#!/usr/bin/env python

# inspect all directories and files in our source tree
# and extract "todo" notes from them
# Note that its best to run this script on a clean branch
# without objects and executables since these might give
# confusing results.

# Written bij: J. de Kloe, KNMI, 12-Jan-2010.

import os

startdir = "./"
output_file = "./todo_list_generated.txt"

print "Inspecting source tree starting at: ",startdir

CountDirs = 1 # the root is not included in the next loop, so start at 1
for (dirpath, dirnames, filenames) in os.walk(startdir):
    for d in dirnames:
        #print "DIR: ",os.path.join(dirpath,d)
        CountDirs = CountDirs + 1

print "The source tree currently contains: ",CountDirs," directories"

files_with_a_todo_note = []
todo_notes = []
for (dirpath, dirnames, filenames) in os.walk(startdir):
    for f in filenames:
        if (not "expected" in f.lower()):
            if (f not in output_file):
                file = os.path.join(dirpath,f)
                for l in open(file).readlines():
                    if ("todo" in l.lower()):
                        todo_notes.append("file: "+file+" ==> "+l)
                        if (not file in files_with_a_todo_note):
                            files_with_a_todo_note.append(file)

print "Nr. of files holding a todo note: ",len(files_with_a_todo_note)
print "Nr. of todo notes: ",len(todo_notes)

fd = open(output_file,"wt")
fd.write("files holding a todo comment:\n")
fd.write("=============================\n")
for f in files_with_a_todo_note:
    fd.write(f+'\n')
fd.write("=============================\n")
for l in todo_notes:
    # no newline needed here, since that is already at of the end of
    # the line due to the readlines() call above
    fd.write(l)
fd.write("=============================\n")
fd.close()
