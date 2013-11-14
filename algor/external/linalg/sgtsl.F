      subroutine sgtsl(kn,pc,pd,pe,pb,kinfo)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
      INTEGER :: IK
      INTEGER(KIND=JPIM) :: kn
      INTEGER(KIND=JPIM) :: kinfo
      REAL(KIND=JPRB) :: pc(kn)
      REAL(KIND=JPRB) :: pd(kn)
      REAL(KIND=JPRB) :: pe(kn)
      REAL(KIND=JPRB) :: pb(kn)
!
!     dgtsl given a general tridiagonal matrix and a right hand
!     side will find the solution.
!
!     on entry
!
!        kn      integer
!                is the order of the tridiagonal matrix.
!
!        pc      real(kn)
!                is the subdiagonal of the tridiagonal matrix.
!                pc(2) through pc(kn) should contain the subdiagonal.
!                on output pc is destroyed.
!
!        pd      real(kn)
!                is the diagonal of the tridiagonal matrix.
!                on output pd is destroyed.
!
!        pe      real(kn)
!                is the superdiagonal of the tridiagonal matrix.
!                pe(1) through pe(kn-1) should contain the superdiagonal.
!                on output pe is destroyed.
!
!        pb      real(kn)
!                is the right hand side vector.
!
!     on return
!
!        pb       is the solution vector.
!
!        kinfo    integer
!                = 0 normal value.
!                = k if the k-th element of the diagonal becomes
!                    exactly zero.  the subroutine returns when
!                    this is detected.
!
!     linpack. this version dated 08/14/78 .
!     jack dongarra, argonne national laboratory.
!     95-01-11 lars isaksen , ECMWF    doctorized
!
!     no externals
!     fortran abs
!
!     internal variables
!
      INTEGER(KIND=JPIM) :: jk,jb,ikp1,inm1,inm2
      REAL(KIND=JPRB) :: zt
!     begin block permitting ...exits to 100
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('SGTSL',0,ZHOOK_HANDLE)
      kinfo = 0
      pc(1) = pd(1)
      inm1 = kn - 1
      if (inm1 .lt. 1) go to 40
         pd(1) = pe(1)
         pe(1) = 0.0_JPRB
         pe(kn) = 0.0_JPRB
!
         do 30 jk = 1, inm1
         ikp1 = jk + 1
!
!        find the largest of the two rows
!
         if (abs(pc(ikp1)) .lt. abs(pc(jk))) go to 10
!
!           interchange row
!
            zt = pc(ikp1)
            pc(ikp1) = pc(jk)
            pc(jk) = zt
            zt = pd(ikp1)
            pd(ikp1) = pd(jk)
            pd(jk) = zt
            zt = pe(ikp1)
            pe(ikp1) = pe(jk)
            pe(jk) = zt
            zt = pb(ikp1)
            pb(ikp1) = pb(jk)
            pb(jk) = zt
   10    continue
!
!           zero elements
!
         if (pc(jk) .ne. 0.0_JPRB) go to 20
            kinfo = jk
!     ............exit
            go to 100
   20    continue
         zt = -pc(ikp1)/pc(jk)
         pc(ikp1) = pd(ikp1) + zt*pd(jk)
         pd(ikp1) = pe(ikp1) + zt*pe(jk)
         pe(ikp1) = 0.
         pb(ikp1) = pb(ikp1) + zt*pb(jk)
   30    continue
   40    continue
         if (pc(kn) .ne. 0.0_JPRB) go to 50
            kinfo = kn
            go to 90
   50    continue
!
!        back solve
!
         inm2 = kn - 2
         pb(kn) = pb(kn)/pc(kn)
         if (kn .eq. 1) go to 80
            pb(inm1) = (pb(inm1) - pd(inm1)*pb(kn))/pc(inm1)
            if (inm2 .lt. 1) go to 70
               do 60 jb = 1, inm2
               ik = inm2 - jb + 1
               pb(ik) = (pb(ik) - pd(ik)*pb(ik+1) - pe(ik)*pb(ik+2))    &
     &                  /pc(ik)
   60          continue
   70       continue
   80    continue
   90    continue
  100 continue
!
      IF (LHOOK) CALL DR_HOOK('SGTSL',1,ZHOOK_HANDLE)
      endsubroutine sgtsl
