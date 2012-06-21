#!/bin/ksh
#
# Generates database specific static stubb file from
# the given SQL filenames
#
# Usage: odb_create_static_stubb.ksh database_name
#
# Output file is called : <database_name>_Sstatic.c
#

if [[ $# -lt 1 ]] ; then
  echo "Usage: $0 database_name [sql_files]" >&2
  exit 1
fi

db=$1
shift

if [[ $# -ge 1 ]] ; then
  sql_files=$*
else
  sql_files=$(\ls [a-z]*.sql 2>/dev/null || :)
fi

stubb_file=${db}_Sstatic.c

cat > $stubb_file <<EOF
#define ODB_GENCODE 0
#include "${db}.h"

PUBLIC void ${db}_static_init() {
ODB_ANCHOR(${db});
EOF

for sql in $sql_files
do
  if [[ -f "$sql" ]] ; then
#    s=$(basename $sql .sql)
    viewnames=$(perl -ne 'print "\L$1\n" if(/^\s*CREATE\s*VIEW\s+(.*?)\s+AS/i);' $sql |\
                perl -pe 's/(\w+)\s*\[\s*(-?\d+)\s*\].*/$1_$2/; s/-/_/g;')
    for s in $viewnames
    do
      echo "ODB_ANCHOR_VIEW(${db}, $s );" >> $stubb_file
    done
  fi
done

echo '}' >> $stubb_file

exit 0
