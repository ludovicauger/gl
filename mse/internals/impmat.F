C     ###### spl f77
      subroutine impmat(a,n,m,i1,i2,j1,j2,nom)

      implicit real*8 (a-h,o-z)

      dimension a(n,m)
      character nom *(*)

c Considerant que la ligne fait 80 c , on peut imprimer
c 9 valeurs par ligne en format g8.2

      nvmax=9

      jj=j2-j1+1
      if(jj.le.nvmax)then
        j01=1
        j02=j2
      else
        j01=j1
        j02=j1+nvmax-1
      endif

      write(6,1000)nom

10    continue
      write(6,2000)(j,j=j01,j02)
      write(6,2001)

      do 20 i=i1,i2
         write(6,3000)i,(a(i,j),j=j01,j02)
20    continue

      j01=j02+1
      if(j01.gt.j2)return
      j02=j01+nvmax-1
      if(j02.gt.j2)j02=j2

      goto 10

1000  format(2(/),' *** matrice ',a10,/)
2000  format(2(/),7x,9(2x,i3,3x))
2001  format(/)
3000  format(1x,i3,3x,9g8.2)

      end
