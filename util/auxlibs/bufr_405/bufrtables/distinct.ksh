#!/usr/bin/ksh

set -e

./clean.sh
cp links.sh links.sh.new

set +e
for f in *.distinct
do
  grep $f links.sh > /dev/null
  if [ $? -ne 0 ]
  then
    echo deleting $f
  fi
done
set -e

for f in *.distinct
do
		t=`echo $f | awk 'BEGIN{FS="";}{print $1;}'`
    md5=`md5sum $f | awk '{print $1;}' `
		df=${t}_${md5}.distinct
		if [ $f != $df ]
		then
        cat links.sh | sed s/$f/$df/g > links.sh.new
        mv links.sh.new links.sh
				if [ ! -f $df ]
				then
          cp $f $df
          chmod +w $df
        fi
		fi
done

chmod +x links.sh
./links.sh

for f in *.TXT
do
		if [ ! -L $f ]
		then
				t=`echo $f | awk 'BEGIN{FS="";}{print $1;}'`
				df=${t}_`md5sum $f | awk '{print $1;}' `.distinct
				if [ ! -f $df ]
				then
						cp $f $df
				fi
		fi
done

cat /dev/null > links.sh
for f in *.TXT
do
		t=`echo $f | awk 'BEGIN{FS="";}{print $1;}'`
		df=${t}_`md5sum $f | awk '{print $1;}' `.distinct
		rm -f $f
		ln -sf $df $f
		echo ln -sf $df $f >> links.sh
done

chmod +x links.sh
