      SUBROUTINE SUJBCOSU(KPRT,KFIL,KLEV,PNM0,PSPEC)


      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NFLEVG   ,NSMAX    ,
     &            NSPEC2G  ,NTMAX
      USE YOMCT0   , ONLY : NPROC
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI      ,RA

#ifdef DOC
!**** *SUJBCOSU* - Enforce compactly supported correlations

!     Purpose. Smooth out ghost increments and spectral sampling noise.
!     --------

!     Interface. CALL SUJBCOSU(KPRT,IFLEV,ZD1,ZD2,ZSPEC)
!     ----------

!     Explicit arguments : In : KPRT = print level
!     -------------------- In : KFIL = variable index (for diagnostics)
!                          In : KLEV = number of spectra to process
!                          In : PNM0(NDGNH,2*NTMAX) = coefficients 
!                                              of Legendre polynomials for m=0
!                          In/out : PSPEC(NFLEVG,0:NSMAX) = correlation
!                                                           power spectra

!     Method.
!     -------
!        Use the Legendre transforms to go between power spectra of 
!     horizontal correlations and polar isotropic covariance structures.
!        Take the square root of the input correlation for the convolution
!     operator in physical space (i.e. for the multiplication in spectral
!     space.
!        Multiply the associated gridpoint structure by a gridpoint mask
!     enforcing compactly supported horizontal correlations. This is
!     equivalent to a convolution in spectral space, i.e. a spectral smoothing.
!        Convolve the resulting function by itself, i.e. square it in spectral
!     space. This guarantees the positive definiteness and compacity of the
!     result, as well as the fidelity to the original correlations inside
!     the mask.
!       (it is not possible to mask the correlation function itself because 
!        this may yield non-positive correlation matrices)

!     Reference. Gaspari & Cohn 1996 (Math Geology), Courtier & al part I 1997
!     ---------  plus some experimentation at AES (P. Gauthier 1996)


!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     97-02-06 F.Bouttier : write original
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Arguments
      REAL,INTENT(INOUT) :: PSPEC(NFLEVG,0:NSMAX)
      REAL,INTENT(IN)    :: PNM0(NDGNH,2*NTMAX)
      INTEGER,INTENT(IN) :: KPRT,KFIL,KLEV

      REAL ZREEL(NBDYSZ,NFLEVG),ZSPECS(NFLEVG,NSPEC2G)
      REAL ZCORSP(0:NSMAX),ZCORGP(NDGL)
      REAL ZBUFSP(0:NSMAX),ZBUFGP(NDGL)
      LOGICAL LLPRT
!     -----------------------------------------------------------------
!     Note the links with the notations of Courtier et al 97, part I :
!         zspec is the power spectrum = (2n+1)bn
!         bn = zspec/(2n+1) is the modal spectrum
!         fn = sqrt(2n+1)bn = zspec/sqrt(2n+1) is the representation
!                      with speree(fn)=gridpoint structure
!         fgscnm=sqrt( (2n+1)/zspec ) is the inverse square root
!         hn = sqrt(sqrt(2n+1)fn) = sqrt(zspec) is the repr of the convol sqrt
!         hn * hn = sqrt(2n+1)fn = zspec
!     here we want to mask speree(hn), rebuild zspec = hn^2 then fgscnm
!     -----------------------------------------------------------------

!        0. Initializations

      ZD1=4000.
      ZD2=ZD1*1.5
      IF (KPRT>=1) WRITE(NULOUT,*) 'SUJBCOSU - masking ',KLEV,' fields',
     &    ' KFIL=',KFIL,' d1,d2(km)=',INT(ZD1),INT(ZD2)

      IF ((ZD1<0.).OR.(ZD2>20000.).OR.(ZD2<0.).OR.(ZD2>20000.)
     &    .OR.(ZD1>ZD2)) CALL ABOR1(' SUJBCOSU : ILLEGAL ZD1 OR ZD2')
      IF(NDGNH/=NDGL/2)
     &   CALL ABOR1(' SUJBCOSU : ODD NDGL IS NOT SUPPORTED')

      LEV_LOOP : DO JLEV=1,KLEV
        IF (KPRT>=2) WRITE(NULOUT,*) 'SUJBCOSU - jfil,jlev=',KFIL,JLEV
        LLPRT=.FALSE.
        IF ((KPRT>=2).AND.
     &          ((JLEV==1).OR.(JLEV==10).OR.(JLEV==26)) ) LLPRT=.TRUE.

!            1. Diagnose initial spectrum and structure

        IF (LLPRT) THEN
          DO JN=0,NSMAX
            ZBUFSP(JN)=PSPEC(JLEV,JN)/SQRT(REAL(2*JN+1))
          ENDDO
          ZSPECS(:,:)=0.
          DO JN=0,NSMAX
            ZSPECS(1,1+2*JN)=ZBUFSP(JN)
          ENDDO
!                  structure diagnostic does not support message passing
          IF (NPROC==1) THEN
            CALL SPEREESM(NFLEVG,1,ZSPECS,ZREEL)
            DO JGL=1,NDGL
              ZBUFGP(JGL)=ZREEL(1+NSTAGP(JGL),1)
            ENDDO
          ENDIF
        ENDIF

!           2.  Take square root of correlation structure
!               Reduce power near truncation to avoid Gibbs effect

        PSPEC(JLEV,NSMAX)  =PSPEC(JLEV,NSMAX)  *0.1
        PSPEC(JLEV,NSMAX-1)=PSPEC(JLEV,NSMAX-1)*0.2
        PSPEC(JLEV,NSMAX-2)=PSPEC(JLEV,NSMAX-2)*0.5
        PSPEC(JLEV,NSMAX-3)=PSPEC(JLEV,NSMAX-3)*0.8
        PSPEC(JLEV,NSMAX-4)=PSPEC(JLEV,NSMAX-4)*0.9
        ZCORSP(:)=SQRT( PSPEC(JLEV,:) )

!           3.  Convert into gridpoint structure with inverse Legendre tranform

        IOF=NTMAX+2
        DO JGL=1,NDGNH
          ZSYM=0.
          ZASY=0.
          DO JN=0,NSMAX,2
            ZSYM=ZSYM+PNM0(JGL,IOF-JN)*ZCORSP(JN)
          ENDDO
          DO JN=1,NSMAX,2
            ZASY=ZASY+PNM0(JGL,IOF-JN)*ZCORSP(JN)
          ENDDO
          ZCORGP(JGL)=ZSYM+ZASY
          ZCORGP(NDGL+1-JGL)=ZSYM-ZASY
        ENDDO

!          4.  Mask the gridpoint structure

        ZMU1=COS(ZD1*1000./RA)
        ZMU2=COS(ZD2*1000./RA)
        DO JGL=1,NDGL
          IF     (RMU(JGL)>ZMU1) THEN
            ZFACT=1.
          ELSEIF (RMU(JGL)<ZMU2) THEN
            ZFACT=0
          ELSE
            ZFACT=0.5+COS( RPI*(ZMU1-RMU(JGL))/(ZMU1-ZMU2) )/2.
          ENDIF
          ZCORGP(JGL)=ZCORGP(JGL)*ZFACT
        ENDDO

!         5.   Convert into spectral repres. with direct Legendre transform

        IOF=NTMAX+2
        ZCORSP(:)=0.
        DO JGL=1,NDGL/2
          ZSYM=ZCORGP(JGL)+ZCORGP(NDGL+1-JGL)
          ZASY=ZCORGP(JGL)-ZCORGP(NDGL+1-JGL)
          DO JN=0,NSMAX,2
            ZCORSP(JN)=ZCORSP(JN)+RW(JGL)*PNM0(JGL,IOF-JN)*ZSYM
          ENDDO
          DO JN=1,NSMAX,2
            ZCORSP(JN)=ZCORSP(JN)+RW(JGL)*PNM0(JGL,IOF-JN)*ZASY
          ENDDO

        ENDDO

!         6.  Go back to power spectrum using autoconvolution

        PSPEC(JLEV,:)=ZCORSP(:)**2

!         7.  Print out diagnostics

        IF (LLPRT) THEN
          DO JN=0,NSMAX
            ZCORSP(JN)=PSPEC(JLEV,JN)/SQRT(REAL(2*JN+1))
          ENDDO
          ZSPECS(:,:)=0.
          DO JN=0,NSMAX
            ZSPECS(1,1+2*JN)=ZCORSP(JN)
          ENDDO
          WRITE(NULOUT,*) 'Diagnostic of spectrum modification :'
          WRITE(NULOUT,*) '''wavenumber n'',''spectrum'''
          WRITE(NULOUT,2216) KFIL,JLEV
2216      FORMAT(1x,'jfil=',i2,'  jlev=',i3)
          DO JN=0,NSMAX
            WRITE(NULOUT,FMT='(1x,i3,2(1x,f18.9))')
     &               JN,ZBUFSP(JN),ZCORSP(JN)
          ENDDO
!                    Structure diagnostic does not support message passing
          IF (NPROC==1) THEN
            CALL SPEREESM(NFLEVG,1,ZSPECS,ZREEL)
            DO JGL=1,NDGL
              ZCORGP(JGL)=ZREEL(1+NSTAGP(JGL),1)
            ENDDO
            WRITE(NULOUT,*) 'Diagnostic of structure modification :'
            WRITE(NULOUT,*) '''distance (km)'',''correlation'''
            WRITE(NULOUT,2216) KFIL,JLEV
            DO JGL=1,NDGL
              WRITE(NULOUT,FMT='(1x,f9.0,2(1x,f18.9))')
     &         (RPI/2.-ASIN(RMU(JGL)))*RA/1000.,ZBUFGP(JGL),ZCORGP(JGL)
            ENDDO
          ENDIF
        ENDIF

      ENDDO LEV_LOOP
      RETURN
      END SUBROUTINE SUJBCOSU




