ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File: tql2.f
c Description:
c Author: Gerald Desroziers
c Created: Fri Nov 15 15:16:17 1991
c Modified: Fri Nov 15 15:16:21 1991 (Gerald Desroziers) desroz@tmn1
c Language: Fortran
c Package: N/A
c Status: Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine tql2_bis(n,d,e,z,ierr)

      implicit real*8 (a-h,o-z)

      integer i,j,k,l,m,ii,n,mml,ierr
      dimension d(n)
      dimension e(n)
      dimension z(n,n)
      real*8 machep

      machep=2.**(-52)
      ierr = 0
      if (n .eq. 1) go to 1001
      do 100 i = 2, n
 100      e(i-1) = e(i)
      f = 0.0
      b = 0.0
      e(n) = 0.0
      do 240 l = 1, n
         j = 0
         h = machep * (abs(d(l)) + abs(e(l)))
         if (b .lt. h) b = h
         do 110 m = l, n
            if (abs(e(m)) .le. b) go to 120
 110         continue
 120          if (m .eq. l) go to 220
 130           if (j .eq. 30) go to 1000
         j = j + 1
         p = (d(l+1) - d(l)) / (2.0 * e(l))
         r = sqrt(p*p+1.0)
         h = d(l) - e(l) / (p + sign(r,p))
         do 140 i = l, n
 140         d(i) = d(i) - h
         f = f + h
         p = d(m)
         c = 1.0
         s = 0.0
         mml = m - l
         do 200 ii = 1, mml
            i = m - ii
            g = c * e(i)
            h = c * p
            if (abs(p) .lt. abs(e(i))) go to 150
            c = e(i) / p
            r = sqrt(c*c+1.0)
            e(i+1) = s * p * r
            s = c / r
            c = 1.0 / r
            go to 160
 150         c = p / e(i)
            r = sqrt(c*c+1.0)
            e(i+1) = s * e(i) * r
            s = 1.0 / r
            c = c * s
 160         p = c * d(i) - s * g
            d(i+1) = h + s * (c * g + s * d(i))
            do 180 k = 1, n
               h = z(k,i+1)
               z(k,i+1) = s * z(k,i) + c * h
               z(k,i) = c * z(k,i) - s * h
 180            continue
 200             continue
         e(l) = s * p
         d(l) = c * p
         if (abs(e(l)) .gt. b) go to 130
 220      d(l) = d(l) + f
 240       continue
      do 300 ii = 2, n
         i = ii - 1
         k = i
         p = d(i)
         do 260 j = ii, n
            if (d(j) .ge. p) go to 260
            k = j
            p = d(j)
 260         continue
         if (k .eq. i) go to 300
         d(k) = d(i)
         d(i) = p
         do 280 j = 1, n
            p = z(j,i)
            z(j,i) = z(j,k)
            z(j,k) = p
 280         continue
 300          continue
      go to 1001
 1000  ierr = l
 1001   return
      end
