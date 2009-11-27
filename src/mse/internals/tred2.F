C     ###### spl f77
      subroutine tred2(n,a,d,e,z)

      implicit real*8 (a-h,o-z)

      integer i,j,k,l,ii,n,jp1
      dimension a(n,n)
      dimension d(n)
      dimension e(n)
      dimension z(n,n)

      do 100 i = 1, n
         do 100 j = 1, i
            z(i,j) = a(i,j)
  100 continue
      if (n .eq. 1) go to 320
      do 300 ii = 2, n
         i = n + 2 - ii
         l = i - 1
         h = 0.0
         scale = 0.0
         if (l .lt. 2) go to 130
         do 120 k = 1, l
  120    scale = scale + abs(z(i,k))
         if (scale .ne. 0.0) go to 140
  130    e(i) = z(i,l)
         go to 290
  140    do 150 k = 1, l
            z(i,k) = z(i,k) / scale
            h = h + z(i,k) * z(i,k)
  150    continue
         f = z(i,l)
         g = -sign(sqrt(h),f)
         e(i) = scale * g
         h = h - f * g
         z(i,l) = f - g
         f = 0.0
         do 240 j = 1, l
            z(j,i) = z(i,j) / (scale * h)
            g = 0.0
            do 180 k = 1, j
  180       g = g + z(j,k) * z(i,k)
            jp1 = j + 1
            if (l .lt. jp1) go to 220
            do 200 k = jp1, l
  200       g = g + z(k,j) * z(i,k)
  220       e(j) = g / h
            f = f + e(j) * z(i,j)
  240    continue
         hh = f / (h + h)
         do 260 j = 1, l
            f = z(i,j)
            g = e(j) - hh * f
            e(j) = g
            do 260 k = 1, j
               z(j,k) = z(j,k) - f * e(k) - g * z(i,k)
  260    continue
         do 280 k = 1, l
  280    z(i,k) = scale * z(i,k)
  290    d(i) = h
  300 continue
  320 d(1) = 0.0
      e(1) = 0.0
      do 500 i = 1, n
         l = i - 1
         if (d(i) .eq. 0.0) go to 380
         do 360 j = 1, l
            g = 0.0
            do 340 k = 1, l
  340       g = g + z(i,k) * z(k,j)
            do 360 k = 1, l
               z(k,j) = z(k,j) - g * z(k,i)
  360    continue
  380    d(i) = z(i,i)
         z(i,i) = 1.0
         if (l .lt. 1) go to 500
         do 400 j = 1, l
            z(i,j) = 0.0
            z(j,i) = 0.0
  400    continue
  500 continue

      return
      end
