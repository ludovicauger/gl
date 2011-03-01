:
#
# Usage: odb_filter.ksh database_name {s|o} cppflags object or source file(s)
#
# The purpose is two-fold:
#
# 1) If the second argument is "s" (stands for source files),
#    then retain all files which are NOT *.sql in the list,
#    and for *.sql files, prefix them as <database_name>_*.sql
#    and remove the original *.sql files from the list.
#    And if the original sql-file did exist in the current dir,
#    then create a symbolic link to renamed sql-file.
#
# 2) If the second argument is "o" (stands for object files),
#    then retain all these files, and search for an object <database_name>.o.
#    If aforementioned object is found, then CPP-preprocess its
#    master source file <database_name>.ddl to figure out which
#    database TABLEs are involved.
#    Once database TABLEs are found, add files <database_name>_T_<table>.o
#    to the list of objects.
#    Also add the static linking stubb file <database_name>_Sstatic.o
#    to the list of objects.
#

MKROOT=${MKROOT:=.}

export MKROOT

list=""

if [[ $# -ge 4 ]] ; then
  db=$1
  mode=$2
  cppflags=$3
  shift 3
  if [[ $mode = s ]] ; then
    sql_files=$(echo $* | perl -pe 's/\s+/\n/g;' | egrep -v $db | perl -ne 'print if (/\.sql$/)')
    if [[ "$sql_files" != "" ]] ; then
      non_sql_files=$(echo $* | perl -pe 's/\s+/\n/g;'  | perl -ne 'print if (!(/\.sql$/))')
      for f in $sql_files
      do
        if [[ -f $f ]] ; then
          \ln -s $f ${db}_$f 2>/dev/null || :
          list="$list ${db}_$f"
        fi
      done
      list="$list $non_sql_files"
    else
      list="$*"
    fi
  elif [[ $mode = o && -f $db.ddl ]] ; then
    f=$(echo $* | perl -pe 's/\s+/\n/g;' | egrep '^'"$db"'.o$' | sort -u | head -1)
    if [[ "$f" = "$db.o" ]] ; then
      export ODBASE=$db
      export CPPFLAGS=$cppflags
      tblobj=$(perl -w $MKROOT/perl/odb_filter_tables.pl $db.ddl| perl -pe 's/(\S+)\s+/$1.o /g')
      list="$db.o $tblobj ${db}_Sstatic.o $*"
    else
      list="$* ${db}_Sstatic.o" # ${db}_Sstatic.o must come AFTER the $*
    fi
  else
    list="$*"
  fi
fi

echo $list
exit 0


