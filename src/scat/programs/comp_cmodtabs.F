      PROGRAM COMP_CMODTABS
C
C**   PROGRAM COMP_CMODTABS
C
C     PURPOSE.
C     --------
C     To produce look-up tables of sigma for given wind and incidence angle
C     For CMOD5-based geophysical model function
C
C           Teta from 15. to 69.  degrees, 1. degree steps =  55 values
C           Phi  from  0. to 180. degrees, 5. degree steps =  37 values
C           F    from  1. to 60.  m/s,    0.5 m/s    steps = 119 values
C
C     INTERFACE.
C     ----------
C
C          computab -i coefs.dat -o cmod.table.ieee
C
C     METHOD.
C     -------
C
C          Tabulate backscatter as function of 
C          incidence angle, wind speed and wind direction
C
C
C     EXTERNALS.
C     ----------
C
C         CALL     CMOD5
C         CALL     PBOPEN
C         CALL     PBWRITE
C         CALL     PBCLOSE
C         FUNCTION IARGC
C
C     REFERENCE.
C     ----------
C
C          none.
C
C     AUTHORS.
C     --------
C
C          Unknown          *ECMWF*       Early 1990s : offline program
C          H Hersbach       *ECMWF*       17/04/08.   : inclusion in scat
C                                                       project
C
C
C     MODIFICATIONS.
C     --------------
C
C
C-----------------------------------------------------------------------
C
c
c*  common tabdata  -  Look-Up Table (LUT) definition and data
c
c     rTable      : Table values
c     jpSize      : Size of table
c     rTetaN      : Minimum incidence angle of LUT
c     rTetaX      : Maximum incidence angle of LUT
c     rDteta      : Incidence angle step in LUT
c     nTeta       : Number of steps in incidence angle
c     rPhiN       : Minimum wind direction in LUT
c     rPhiX       : Maximum wind direction in LUT
c     rDphi       : Wind direction step in LUT
c     nPhi        : Number of steps in wind direction
c     rFn         : Minimum wind speed in LUT
c     rFx         : Maximum wind speed in LUT
c     rDf         : Wind speed step in LUT
c     nF          : Number of steps in wind speed
c

      IMPLICIT NONE

      integer, parameter :: nTeta = 55, nPhi = 37, nF = 119 
      integer, parameter :: jpSize = nTeta*nPhi*nF, NCMBYTES=8

      real*8             :: rTable(jpSize)
      real*8             :: rTetaN, rTetaX, rDteta
      real*8             :: rPhiN,  rPhiX,  rDphi
      real*8             :: rFn,    rFx,    rDf
      real*8             :: zteta, zphi, zf, cmod5

      integer            :: iargc,narg,j
      integer            :: InTb,jT,jP,F,ibuflin,iunit,iret
      logical            :: li,lo

      character*256      :: coefs_file,table_file,carg(10)

      data
     +     rTetaN, rTetaX, rDteta
     +   , rPhiN,  rPhiX,  rDphi
     +   , rFn,    rFx,    rDf
     +   / 15.,    69.,    1.
     +   , 0.,     180.,   5.
     +   , 1.,     60.,    0.5 /

C
C     GET INPUT AND OUTPUT FILE NAMES
C
      narg=iargc()
      IF (narg.lt.4) THEN
         print*,'Usage -- computab -i coefs.dat -o table.ieee'
         stop
      ENDIF
C
      DO j=1,narg
         call getarg(j,carg(j))
      ENDDO
C

      li=.FALSE. ; lo=.FALSE.
      do j=1,narg,2
        if(carg(j).eq.'-i') then
          coefs_file=carg(j+1) 
          li=.TRUE.
          elseif(carg(j).eq.'-o') then
             table_file=carg(j+1)
             lo=.TRUE.
        else
         print*,'Usage -- comp_cmodtabs -i coefs_file -o table_file'
          stop
        endif
      enddo
C
      if((.not.li).or.(.not.lo)) then
         print*,'Usage -- comp_cmodtabs -i coefs_file -o table_file'
          stop
      end if

C     Open input file
      open(510,file=coefs_file)

C     GENERATE TABLES
C
C     2. Loop over incidence angles
      InTb = 1
      zTeta = rTetaN
      do jT = 1, nTeta
C
C       2.1 Loop over directions
        zPhi = rPhiN
        do jP = 1, nPhi
C
C         2.1.1 Loop over windspeed
          zF = rFn
          do F = 1, nF
            rTable(InTb) = cmod5( zF, zPhi, zTeta, 0.)
            InTb  = InTb + 1
            zF = zF + rDf
          enddo
          zPhi = zPhi + rDphi
        enddo
        zTeta = zTeta + rDteta
      enddo

      write(*,*) 'tab: max, min ',maxval(rTable),minval(rTable)
       do j=1,20
          write(*,'(I3,E12.5)')j,rTable(10000*j)
       enddo

C     STORE TABLES
C
      IBUFLIN  = jpsize * NCMBYTES

c     open and write output file
      iret=0
      call pbopen (iunit,table_file,'w',iret)
      write(*,*)'hoi: ',iunit,iret,table_file
      call pbwrite(iunit,rTable,ibuflin,iret)
      write(*,*)'hoi: ',iunit,iret
      call pbclose(iunit,iret)
C
      end

