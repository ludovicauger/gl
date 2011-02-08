!     ######spl
      function ichsamax(n,sx,incx)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
c
c     finds the index of element having max. absolute value.
c     jack dongarra, linpack, 3/11/78.
c     modified 3/93 to return if incx .le. 0.
c     modified 12/3/93, array(1) declarations changed to array(*)
c
      integer ichsamax
      real sx(*),smax
      integer i,incx,ix,n
c
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('ICHSAMAX',0,ZHOOK_HANDLE)
      ichsamax = 0
      if( n.lt.1 .or. incx.le.0 )  THEN 
        IF (LHOOK) CALL DR_HOOK('ICHSAMAX',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
      ichsamax = 1
      if(n.eq.1) THEN 
        IF (LHOOK) CALL DR_HOOK('ICHSAMAX',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
      if(incx.eq.1)go to 20
c
c        code for increment not equal to 1
c
      ix = 1
      smax = abs(sx(1))
      ix = ix + incx
      do 10 i = 2,n
         if(abs(sx(ix)).le.smax) go to 5
         ichsamax = i
         smax = abs(sx(ix))
    5    ix = ix + incx
   10 continue
      IF (LHOOK) CALL DR_HOOK('ICHSAMAX',1,ZHOOK_HANDLE)
      return
c
c        code for increment equal to 1
c
   20 smax = abs(sx(1))
      do 30 i = 2,n
         if(abs(sx(i)).le.smax) go to 30
         ichsamax = i
         smax = abs(sx(i))
   30 continue
      IF (LHOOK) CALL DR_HOOK('ICHSAMAX',1,ZHOOK_HANDLE)
      return
      end
