!     ######spl
      SUBROUTINE setozo(dobnew,
     $     nz,z,nw,wl,
     $     xso3,s226,s263,s298,tlay,
     $     dto3)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK


      IMPLICIT NONE
C_________________________________________________
Cks:   INCLUDE 'params' has been inserted here
C_________________________________________________
C BROADLY USED PARAMETERS:
C_________________________________________________
C i/o file unit numbers
      INTEGER kout, kin 
C output
      PARAMETER(kout=6)
C input
      PARAMETER(kin=78)
C_________________________________________________
C altitude, wavelength grids
      INTEGER kz, kw
C altitude
      PARAMETER(kz=151)
C wavelength
      PARAMETER(kw=150)
C_________________________________________________
C number of weighting functions
      INTEGER ks, kj
C  wavelength dependent
      PARAMETER(ks=40)
C  wavelength and altitude dependent
      PARAMETER(kj=50)

C delta for adding points at beginning or end of data grids
      REAL deltax
      PARAMETER (deltax = 1.E-4)

C some constants...

C pi:
      REAL pi
      PARAMETER(pi=3.1415926535898)

C radius of the earth:
      REAL radius
      PARAMETER(radius=6.371E+3)

C largest number of the machine:
      REAL largest
      PARAMETER(largest=1.E+36)
C_________________________________________________

      INTEGER kdata
      PARAMETER(kdata=150)

C*******
C input:
C*******

C grids:
      REAL wl(kw)
      REAL z(kz)
      INTEGER nw
      INTEGER nz
C ozone absorption cross sections at 226, 263, and 298 K:
      REAL xso3(kw), s226(kw),s263(kw),s298(kw)
      REAL dobnew
C mid-layer temperature:
      REAL tlay(kz) 

C*******
C output:
C*******
      REAL dto3(kz,kw)


C*******
C local:
C*******

      REAL cz(kz)

C ozone profile data:

      REAL zd(kdata), o3(kdata)
      REAL cd(kdata)
      REAL hscale
      REAL dobold, scale
      REAL colold, colnew
      REAL so3

C other:
      INTEGER i, iw, nd

C*******
C External functions:
C*******
      REAL fsum
      EXTERNAL fsum
C_______________________________________________________________________


C read in ozone profile

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('SETOZO',0,ZHOOK_HANDLE)
      WRITE(kout,*) 'ozone profile: USSA, 1976'

      OPEN(kin,FILE='DATAE1/ATM/ussa.ozone',STATUS='old')
      DO i = 1, 7
        READ(kin,*)
      ENDDO
      nd = 1
 4    CONTINUE
         READ(kin,*,END=5) zd(nd), o3(nd)
         nd = nd+1
         GOTO 4
 5    CONTINUE
      CLOSE(kin)
      nd = nd-1

C compute column increments

      DO 11, i = 1, nd - 1
         cd(i) = (o3(i+1)+o3(i)) * 1.E5 * (zd(i+1)-zd(i)) / 2. 
   11 CONTINUE

C Include exponential tail integral from infinity to 50 km,
C fold tail integral into top layer
C specify scale height near top of data.

      hscale = 4.50e5
      cd(nd-1) = cd(nd-1) + hscale * o3(nd)

C alternative input ozone concentration data could include, e.g., 
C a read file here:

C**********
C********** end data input.

C Compute column increments on standard z-grid.  

      CALL inter3(nz,z,cz, nd,zd,cd, 1)

C scale values of cz(i) by any dobson unit

      colold = fsum(nz-1,cz)
      dobold = colold/2.687e16
      WRITE(kout,100) colold, dobold
  100 FORMAT(5x,'old O3 Column = ', 1pe11.4,1x,'# cm-2  = ',
     $     0pf8.2, '  Dobson Units ')

      if (dobnew .lt. 0.) then
         scale = 1.
      else
         scale = dobnew/dobold
      endif

      do i = 1, nz-1
         cz(i) = cz(i) * scale
      enddo
      colnew = fsum(nz-1,cz)
      WRITE(kout,105) colnew, colnew/2.687E16
  105 format(5x,'new O3 Column = ', 1pe11.4,1x,'# cm-2  = ',
     $     0pf8.2, '  Dobson Units ')

C***********************************
C calculate ozone optical depth for each layer, with temperature 
C correction.  Output, dto3(kz,kw)

      DO 20, iw = 1, nw-1
         so3 = xso3(iw)
         DO 10, i = 1, nz - 1

            IF ( wl(iw) .GT. 240.5  .AND. wl(iw+1) .LT. 350. ) THEN
               IF (tlay(i) .LT. 263.) THEN
                  so3 = s226(iw) + (s263(iw)-s226(iw)) / (263.-226.) *
     $                 (tlay(i)-226.)
               ELSE
                  so3 = s263(iw) + (s298(iw)-s263(iw)) / (298.-263.) *
     $              (tlay(i)-263.)
               ENDIF
            ENDIF

            dto3(i,iw) = cz(i)*so3

   10    CONTINUE
   20 CONTINUE
C_______________________________________________________________________

      IF (LHOOK) CALL DR_HOOK('SETOZO',1,ZHOOK_HANDLE)
      RETURN
      END
