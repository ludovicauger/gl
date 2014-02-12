#!/usr/bin/env csh

echo "----------------"
echo "difftool result:"
echo "----------------"
./difftool testfile.difftool1.txt testfile.difftool2.txt

echo "----------------"
echo "diff -b result:"
echo "----------------"
diff -b testfile.difftool1.txt testfile.difftool2.txt
