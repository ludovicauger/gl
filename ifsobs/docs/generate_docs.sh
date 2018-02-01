#!/usr/bin/ksh
# Auto-generate documentation from inline doc comments

# This script should be run from the top level of the git work-tree
dirname=`basename $(pwd)`
if [[ $dirname != "ifsobs" ]];then
  echo "Please cd into the top level ifsobs directory and rerun from there"
  exit 1
fi

DOCDIR=docs

############# Types ###############################
OPTIONS="--types 1 --mode md --documented 1"   # output in Markdown (md) format suitable for viewing in source code browser. Only output documentation for documented items.
SRCDIR=src

# Generatre doc pages, one per file
CHANGES=0
LIST_OF_API_FILES="dbase/dbase_mod dbase/dbase_factory_mod dbase_view/dbase_view_mod dbase_view/column_mod aux/ll_mod aux/hash_map_mod"
for file in $LIST_OF_API_FILES;do

 # Only re-generature docs for files that have been modified since last commit
 #git diff --cached --quiet ${SRCDIR}/${file}.F90
 #git diff --quiet ${SRCDIR}/${file}.F90


# if [[ $? -ne 0 ]];then
   echo 'Updating documentation for : '$file.F90
   python $DOCDIR/autodocf03.py ${SRCDIR}/${file}.F90 ${DOCDIR}/`basename ${file}`.md $OPTIONS
   CHANGES=1
   git add ${DOCDIR}/`basename ${file}`.md

# fi
done

############# Parallel layer ######################
OPTIONS="--procedures 1 --mode md --documented 1 --private 1"
SRCDIR=src

# Generatre doc pages, one per file
CHANGES=0
LIST_OF_PARALLEL_FILES="parallel/dbase_view_parallel_mod"
for file in $LIST_OF_PARALLEL_FILES;do

 # Only re-generature docs for files that have been modified since last commit
# git diff --cached --quiet ${SRCDIR}/${file}.F90
# git diff --quiet ${SRCDIR}/${file}.F90

# if [[ $? -ne 0 ]];then
   echo 'Updating documentation for : '$file.F90
   python $DOCDIR/autodocf03.py ${SRCDIR}/${file}.F90 ${DOCDIR}/`basename ${file}`.md $OPTIONS
   CHANGES=1
   git add ${DOCDIR}/`basename ${file}`.md
# fi
done


############# Tools ###############################
OPTIONS="--programs 1 --mode md --documented 1"   # output in Markdown (md) format suitable for viewing in source code browser. Only output documentation for documented items.
SRCDIR=src

# Generatre doc pages, one per file
LIST_OF_TOOL_FILES="tools/convert_dbase tools/map_dbase tools/filter_dbase tools/cat_dbase tools/partition_dbase"
for file in $LIST_OF_TOOL_FILES;do

 # Only re-generature docs for files that have been modified since last commit
# git diff --cached --quiet ${SRCDIR}/${file}.F90
# git diff --quiet ${SRCDIR}/${file}.F90

# if [[ $? -ne 0 ]];then
   echo 'Updating documentation for : '$file.F90
   python $DOCDIR/autodocf03.py ${SRCDIR}/${file}.F90 ${DOCDIR}/`basename ${file}`.md $OPTIONS
   CHANGES=1
   git add ${DOCDIR}/`basename ${file}`.md
# fi
done

################# Index page ########################
# Generate top level index page  (if any files have been modified)
if [[ $CHANGES == 1 ]];then
   REF_API_FILENAME=$DOCDIR/README.md
   echo "ifsobs API reference:" > $REF_API_FILENAME
   echo "=====================" >>  $REF_API_FILENAME
   echo "" >> $REF_API_FILENAME
   echo "Objects:" >> $REF_API_FILENAME
   echo "--------" >> $REF_API_FILENAME
   echo ""

   for file in $LIST_OF_API_FILES;do
     echo "* [`basename $file`](./`basename ${file}`.md)" >> $REF_API_FILENAME
   done

   echo "" >> $REF_API_FILENAME
   echo "Parallel layer:" >> $REF_API_FILENAME
   echo "------" >> $REF_API_FILENAME
   echo "" >> $REF_API_FILENAME
   for file in $LIST_OF_PARALLEL_FILES;do 
     echo "* [`basename $file`](./`basename ${file}`.md)" >> $REF_API_FILENAME
   done


   echo "" >> $REF_API_FILENAME
   echo "Tools:" >> $REF_API_FILENAME
   echo "------" >> $REF_API_FILENAME
   echo "" >> $REF_API_FILENAME
   for file in $LIST_OF_TOOL_FILES;do 
     echo "* [`basename $file`](./`basename ${file}`.md)" >> $REF_API_FILENAME
   done

   git add $REF_API_FILENAME
fi




