MODULE CONTROL_VECTORS

!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   -------------- 
!     Original   02-08-01  
!     Y.Tremolet 02-08-20  Split in several files.
!     C.Fischer  03-03-05  Aladin spectral treatment added.
!      N.B.1: the mean wind profiles, 2*nflev values, resp. mean U and mean V,
!             are treated as an extra appended stripe to the control vector
!             (addressed between bgn_la and end_la, as proposed by yannick).
!             however, they do actually belong to the Aladin state vector as well,
!             so that I decided to include them inside the spectral_fields
!             f90 structure (spec%sp1d). this somewhat mixed situation looks
!             uggly, but appears to me as the best compromise between 2 conflicting
!             properties of these bloody dangerous coefficients: they are part
!             of the spectral state, but they are not at all distributed the
!             same way as the usual (horizontal) spectral fields.
!             Actually, the mean wind profiles are assumed to be duplicated on
!             all processors (the Aladin/IFS code should make sure that SPA1
!             is indeed present and equal on all procs, as output from the direct
!             spectral transforms).
!      N.B.2: the 1D spectral profiles in the control vector are controlled
!             by two distinct variables:
!             * key cva%lam1d  tells you that this appendix indeed should be
!               present in the control
!             * integer cva%ns1d tells you how many fields it contains. This is
!               usually 2 (or 0 if absent) for zonal and meridional mean winds
!             Note that the CONTROL_VECTORS module now handles two distinct
!             logicals for aladin: one simply tells that we must handle the
!             Aladin horizontal spectra (key LELAM in CONTROL_VECTOR_DATA) while
!             the other tells that the mean wind is or not in the cv (key cva%lam1d
!             which used to be cva%lelam in Yannick's original version).
!      N.B.3: for Ald, very strictly coding, one should also modify the
!             nserr truncation into nserr+nmserr to level up with nsmax+nmsmax.
!             the present use of only one nserr dictates that the model error
!             control variable only works for square domains.
!      N.B.4: the mean wind component would also be missing in the model error
!             term since it belongs to the state vector.
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE CONTROL_VECTORS_DATA, ONLY: nsmax, nmsmax, nserr, nobtov, nobtovg, nvatovv, nparam, &
                              & nflevl, nflevg, mytovoff, nctl3, nctl2, nctl1, &
                              & ngrb3, ngrb2, mylevs, ltovscv, lmoderr, lelam
USE SPECTRAL_FIELDS
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE
PRIVATE
PUBLIC control_vector, setup_ctlvec, allocate_ctlvec, deallocate_ctlvec, &
     & ASSIGNMENT(=), OPERATOR(.EQV.), OPERATOR(.NEQV.), INVERSE, &
     & DOT_PRODUCT, MAXVAL, MINVAL, SUM, CTLVEC_SQNORM

! ------------------------------------------------------------------

TYPE CONTROL_VECTOR
  REAL(KIND=JPRB), POINTER :: data(:) => NULL()
  LOGICAL :: lalloc = .false.
  INTEGER(KIND=JPIM) :: nsizel, nsizeg
  LOGICAL :: lmoderr, ltovscv, lam1d
  INTEGER(KIND=JPIM) :: nsmax, nmsmax, nserr, ns3d, ns2d, ns1d, npara
  REAL(KIND=JPRB), POINTER :: initcv(:) => NULL()
  REAL(KIND=JPRB), POINTER :: moderr(:) => NULL()
  REAL(KIND=JPRB), POINTER :: tovscv(:) => NULL()
  REAL(KIND=JPRB), POINTER :: lamcv (:) => NULL()
  REAL(KIND=JPRB), POINTER :: params(:) => NULL()
END TYPE CONTROL_VECTOR

! ------------------------------------------------------------------

INTERFACE allocate_ctlvec
MODULE PROCEDURE allocate_cv, allocate_cv_cv
END INTERFACE

INTERFACE ASSIGNMENT (=)
MODULE PROCEDURE assign_cv_cv, assign_scalar_cv, assign_ar_cv, assign_cv_ar
END INTERFACE

INTERFACE INVERSE
MODULE PROCEDURE inverse_cv, inverse_cv_cv
END INTERFACE

INTERFACE DOT_PRODUCT
MODULE PROCEDURE dot_product_cv_cv, dot_product_weight
END INTERFACE

INTERFACE CTLVEC_SQNORM
MODULE PROCEDURE cv_sqnorm1, cv_sqnorm4
END INTERFACE

INTERFACE MAXVAL
MODULE PROCEDURE maxval_cv
END INTERFACE

INTERFACE MINVAL
MODULE PROCEDURE minval_cv
END INTERFACE

INTERFACE SUM
MODULE PROCEDURE sum_cv
END INTERFACE

INTERFACE OPERATOR (.EQV.)
MODULE PROCEDURE equiv_cv
END INTERFACE

INTERFACE OPERATOR (.NEQV.)
MODULE PROCEDURE nequiv_cv
END INTERFACE

INTERFACE check
MODULE PROCEDURE check_cv, check_cv_cv
END INTERFACE

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE setup_ctlvec(kctl3,kctl2,kctl1,kgrb3,kgrb2,ksmax,kmsmax,ldmerr,kserr, &
                      & ldtovs,kobtov,kobtovg,kvatovv,ldlam,kflevl,kflevg, &
                      & kvatovoff,kylevs,kparam)

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: kctl3,kctl2,kctl1,ksmax,kmsmax,kserr,kparam
INTEGER(KIND=JPIM), INTENT(IN) :: kgrb3(kctl3),kgrb2(kctl2)
LOGICAL, INTENT(IN) :: ldmerr, ldtovs
INTEGER(KIND=JPIM), INTENT(IN) :: kobtov, kobtovg, kvatovv
LOGICAL, INTENT(IN) :: ldlam
INTEGER(KIND=JPIM), INTENT(IN) :: kflevl, kflevg, kvatovoff
INTEGER(KIND=JPIM), INTENT(IN) :: kylevs(kflevl)

nctl2=kctl2
nctl3=kctl3
IF (.NOT.ALLOCATED(ngrb2)) ALLOCATE(ngrb2(nctl2))
IF (.NOT.ALLOCATED(ngrb3)) ALLOCATE(ngrb3(nctl3))
nctl1=kctl1
ngrb2(:)=kgrb2(:)
ngrb3(:)=kgrb3(:)
nsmax=ksmax
nmsmax=kmsmax
lmoderr=ldmerr
nserr=kserr
ltovscv=ldtovs
nobtov =kobtov
nobtovg=kobtovg
nvatovv=kvatovv
lelam=ldlam
nflevl=kflevl
nflevg=kflevg
mytovoff=kvatovoff
IF (.NOT.ALLOCATED(MYLEVS)) ALLOCATE(MYLEVS(nflevl))
MYLEVS(:)=kylevs(:)
nparam=kparam

write(*,*)'SETUP_CTLVEC: CONTROL_VECTOR type has been setup.'
write(*,*)'SETUP_CTLVEC: LMODERR, LTOVSCV, LELAM=',lmoderr,ltovscv,lelam
write(*,*)'SETUP_CTLVEC: NPARAM=',nparam

RETURN
END SUBROUTINE setup_ctlvec

! ------------------------------------------------------------------

SUBROUTINE allocate_cv(cv,ksmax,kmsmax,kserr,kparam,ldmerr,ldtovs,ldlam,ks3d,ks2d,ks1d)

TYPE(control_vector), INTENT(OUT) :: cv
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: ksmax,kmsmax,kserr,kparam
LOGICAL, OPTIONAL, INTENT(IN) :: ldmerr,ldtovs,ldlam
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: ks3d, ks2d, ks1d

INTEGER(KIND=JPIM) :: ilen,bgn_ic,end_ic,bgn_me,end_me,bgn_tv,end_tv,bgn_la,end_la,bgn_pa,end_pa
TYPE(SPECTRAL_FIELD) :: zfld

! Default values
cv%nsmax = nsmax
cv%nmsmax = nmsmax
cv%nserr = nserr
cv%lmoderr=lmoderr
cv%ltovscv=ltovscv
cv%lam1d  =lelam
cv%ns2d  = nctl2
cv%ns3d  = nctl3
cv%ns1d  = nctl1
cv%npara = nparam

! Check for optional arguments
IF (PRESENT(ksmax)) cv%nsmax=ksmax
IF (PRESENT(kmsmax)) cv%nmsmax=kmsmax
IF (PRESENT(kserr)) cv%nserr=kserr
IF (PRESENT(ldmerr)) cv%lmoderr=ldmerr
IF (PRESENT(ldtovs)) cv%ltovscv=ldtovs
IF (PRESENT(ldlam )) cv%lam1d  =ldlam
IF (PRESENT(ks2d)) cv%ns2d=ks2d
IF (PRESENT(ks3d)) cv%ns3d=ks3d
IF (PRESENT(ks1d)) cv%ns1d=ks1d
IF (PRESENT(kparam)) cv%npara=kparam

!cf To avoid stupid array bound violation
IF (cv%ns1d==0) cv%lam1d=.false.

CALL inq_spec(zfld,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d)
ilen=zfld%nspsizel
bgn_ic=1
end_ic=ilen
cv%nsizel=ilen
ilen=zfld%nspsizeg
cv%nsizeg=ilen
CALL deallocate_spec(zfld)

IF (cv%lmoderr) THEN
  CALL inq_spec(zfld,cv%nserr,cv%nserr,cv%ns3d,cv%ns2d,cv%ns1d)
  ilen=zfld%nspsizel
  bgn_me = cv%nsizel + 1
  end_me = cv%nsizel + ilen
  cv%nsizel = cv%nsizel + ilen
  ilen=zfld%nspsizeg
  cv%nsizeg = cv%nsizeg + ilen
  CALL deallocate_spec(zfld)
ENDIF

IF (cv%ltovscv) THEN
  ilen = nobtov*nvatovv
  bgn_tv = cv%nsizel + 1
  end_tv = cv%nsizel + ilen
  cv%nsizel = cv%nsizel + ilen
  cv%nsizeg = cv%nsizeg + nobtovg*nvatovv
ENDIF

IF (cv%lam1d) THEN
  ilen=nflevl*cv%ns1d
  bgn_la = cv%nsizel + 1
  end_la = cv%nsizel + ilen
  cv%nsizel = cv%nsizel + ilen
  cv%nsizeg = cv%nsizeg + nflevg*cv%ns1d
ENDIF

IF (cv%npara>0) THEN
  bgn_pa = cv%nsizel + 1
  end_pa = cv%nsizel + cv%npara
  cv%nsizel = cv%nsizel + cv%npara
  cv%nsizeg = cv%nsizeg + cv%npara
ENDIF

ALLOCATE(cv%data(1:cv%nsizel))
cv%lalloc = .true.

cv%initcv => cv%data(bgn_ic:end_ic)
IF (cv%lmoderr) cv%moderr => cv%data(bgn_me:end_me)
IF (cv%ltovscv) cv%tovscv => cv%data(bgn_tv:end_tv)
IF (cv%lam1d  ) cv%lamcv  => cv%data(bgn_la:end_la)
IF (cv%npara>0) cv%params => cv%data(bgn_pa:end_pa)

RETURN
END SUBROUTINE allocate_cv

! ------------------------------------------------------------------

SUBROUTINE allocate_cv_cv(cv,cvin)
TYPE(control_vector), INTENT(OUT) :: cv
TYPE(control_vector), INTENT(IN) :: cvin
LOGICAL llmerr,lltovs,lllam

llmerr=cvin%lmoderr
lltovs=cvin%ltovscv
lllam =cvin%lam1d

CALL allocate_cv(cv, ksmax=cvin%nsmax, kmsmax=cvin%nmsmax, kserr=cvin%nserr, kparam=cvin%npara, &
               & ldmerr=llmerr, ldtovs=lltovs, ldlam=lllam, &
               & ks3d=cvin%ns3d, ks2d=cvin%ns2d, ks1d=cvin%ns1d)

RETURN
END SUBROUTINE allocate_cv_cv

! ------------------------------------------------------------------

SUBROUTINE deallocate_ctlvec(cv)
TYPE(control_vector), INTENT(INOUT) :: cv

IF (ASSOCIATED(cv%initcv)) NULLIFY(cv%initcv)
IF (ASSOCIATED(cv%moderr)) NULLIFY(cv%moderr)
IF (ASSOCIATED(cv%tovscv)) NULLIFY(cv%tovscv)
IF (ASSOCIATED(cv%lamcv )) NULLIFY(cv%lamcv )
IF (ASSOCIATED(cv%params)) NULLIFY(cv%params)
IF (ASSOCIATED(cv%data)) DEALLOCATE(cv%data)
cv%lalloc = .false.

RETURN
END SUBROUTINE deallocate_ctlvec

! ------------------------------------------------------------------

SUBROUTINE assign_cv_cv(cv1,cv2)
TYPE(control_vector), INTENT(INOUT) :: cv1
TYPE(control_vector), INTENT(IN)    :: cv2
TYPE(spectral_field) :: zspec1, zspec2

CALL check(cv1)
CALL check(cv2)
IF (cv1.NEQV.cv2) THEN
  CALL ABOR1('Control vectors are incompatible')
ENDIF

IF ((cv1%nsmax==cv2%nsmax) .AND. (cv1%nserr==cv2%nserr) .AND. &
 &((cv1%nmsmax==cv2%nmsmax).OR.(.NOT.LELAM))) THEN
  cv1%data = cv2%data
ELSE
  IF (cv1%nsmax==cv2%nsmax .AND. ((cv1%nmsmax==cv2%nmsmax).OR.(.NOT.LELAM))) THEN
    cv1%initcv(:) = cv2%initcv(:)
  ELSE
    CALL allocate_spec(zspec1,cv1%nsmax,cv1%nmsmax,cv1%ns3d,cv1%ns2d,cv1%ns1d,ngrb3,ngrb2)
    CALL allocate_spec(zspec2,cv2%nsmax,cv2%nmsmax,cv2%ns3d,cv2%ns2d,cv2%ns1d,ngrb3,ngrb2)
    zspec2=cv2%initcv(:)
    zspec1=zspec2  ! spectral_field type does change of resolution
    cv1%initcv(:)=zspec1
    CALL deallocate_spec(zspec1)
    CALL deallocate_spec(zspec2)
  ENDIF
  IF (cv1%lmoderr) THEN
    IF (cv1%nserr==cv2%nserr) THEN
      cv1%moderr(:) = cv2%moderr(:)
    ELSE
      CALL allocate_spec(zspec1,cv1%nserr,cv1%nserr,cv1%ns3d,cv1%ns2d,cv1%ns1d,ngrb3,ngrb2)
      CALL allocate_spec(zspec2,cv2%nserr,cv2%nserr,cv2%ns3d,cv2%ns2d,cv2%ns1d,ngrb3,ngrb2)
      zspec2=cv2%moderr(:)
      zspec1=zspec2  ! spectral_field type does change of resolution
      cv1%moderr(:)=zspec1
      CALL deallocate_spec(zspec1)
      CALL deallocate_spec(zspec2)
    ENDIF
  ENDIF
  IF (cv1%ltovscv) THEN
    cv1%tovscv(:) = cv2%tovscv(:)
  ENDIF
  IF (cv1%lam1d) THEN
    cv1%lamcv(:) = cv2%lamcv(:)
  ENDIF
  IF (cv1%npara>0) THEN
    cv1%params(:) = cv2%params(:)
  ENDIF
ENDIF

RETURN
END SUBROUTINE assign_cv_cv

! ------------------------------------------------------------------

SUBROUTINE assign_scalar_cv(cv,scalar)
TYPE(control_vector), INTENT(INOUT) :: cv
REAL(KIND=JPRB), INTENT(IN) :: scalar

CALL check(cv)
cv%data = scalar

RETURN
END SUBROUTINE assign_scalar_cv

! ------------------------------------------------------------------

SUBROUTINE assign_ar_cv(cv,pvec)
TYPE(control_vector), INTENT(INOUT) :: cv
REAL(KIND=JPRB), INTENT(IN) :: pvec(:)
INTEGER(KIND=JPIM) :: ilen, ioff, jf, jj, jl, il
TYPE(SPECTRAL_FIELD) :: zfld

CALL check(cv)

IF (SIZE(pvec) == cv%nsizel) then
  cv%data = pvec
ELSEIF (SIZE(pvec) == cv%nsizeg) then
  CALL allocate_spec(zfld,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d,ngrb3,ngrb2)
  ilen=zfld%nspsizeg
  zfld=pvec(1:ilen)
  cv%initcv(:)=zfld
  ioff=ilen
  CALL deallocate_spec(zfld)
  IF (cv%lmoderr) THEN
    CALL allocate_spec(zfld,cv%nserr,cv%nserr,cv%ns3d,cv%ns2d,cv%ns1d,ngrb3,ngrb2)
    ilen=zfld%nspsizeg
    zfld=pvec(ioff+1:ioff+ilen)
    cv%moderr(:)=zfld
    ioff=ioff+ilen
    CALL deallocate_spec(zfld)
  ENDIF
  IF (cv%ltovscv) THEN
    jl=0
    DO jf=1,NVATOVV
      DO jj=1,NOBTOV
        jl=jl+1
        cv%tovscv(jl)=pvec(ioff+mytovoff+jj)
      ENDDO
      ioff=ioff+NOBTOVG
    ENDDO
  ENDIF
  IF (cv%lam1d) THEN
    jj=0
    DO jf=1,cv%ns1d
      DO jl=1,NFLEVL
        il=MYLEVS(jl)
        jj=jj+1
        cv%lamcv(jj)=pvec(ioff+il)
      ENDDO
      ioff=ioff+NFLEVG
    ENDDO
  ENDIF
  IF (cv%npara>0) THEN
    DO jf=1,cv%npara
      cv%params(jf)=pvec(ioff+jf)
    ENDDO
    ioff=ioff+cv%npara
  ENDIF
ELSE 
  CALL ABOR1('Error: cannot assign array to control vector')
ENDIF

RETURN
END SUBROUTINE assign_ar_cv

! ------------------------------------------------------------------

SUBROUTINE assign_cv_ar(pvec,cv)
REAL(KIND=JPRB), INTENT(OUT) :: pvec(:)
TYPE(control_vector), INTENT(IN) :: cv

CALL check(cv)
IF (SIZE(pvec) == cv%nsizel) then
  pvec = cv%data
ELSEIF (SIZE(pvec) == cv%nsizeg) then
!  This case has to come after the preceeding one so that it isn't
!  executed if running on one processor.
  CALL ABOR1('Assign vector to global array would be very expensive')
ELSE 
  CALL ABOR1('Error: cannot assign control vector to array')
ENDIF

RETURN
END SUBROUTINE assign_cv_ar

! ------------------------------------------------------------------

SUBROUTINE inverse_cv(cv)
TYPE(control_vector), INTENT(INOUT) :: cv

! divide_cv fails on zero, inverse sets output to zero.
CALL check(cv)
WHERE (cv%data /= 0.0_JPRB)
 cv%data = 1.0_JPRB/cv%data
ENDWHERE

RETURN
END SUBROUTINE inverse_cv

! ------------------------------------------------------------------

SUBROUTINE inverse_cv_cv(cvin,cvout)
TYPE(control_vector), INTENT(IN)    :: cvin
TYPE(control_vector), INTENT(INOUT) :: cvout

! divide_cv fails on zero, inverse sets output to zero.
CALL check(cvin,cvout)

WHERE (cvin%data == 0.0_JPRB)
 cvout%data = 0.0_JPRB
ELSEWHERE
 cvout%data = 1.0_JPRB/cvin%data
ENDWHERE

RETURN
END SUBROUTINE inverse_cv_cv

! ------------------------------------------------------------------

SUBROUTINE check_cv(cv)
TYPE(control_vector), INTENT(IN) :: cv

IF (.NOT.(cv%lalloc)) THEN
  CALL ABOR1('Control vector not allocated')
ENDIF
!yt the following is temporary, lalloc can be removed after
!yt this has been tested.
IF (ASSOCIATED(cv%data) .AND. .NOT.(cv%lalloc)) THEN
  CALL ABOR1('Control vector associated but not lalloc')
ENDIF
IF (.NOT.ASSOCIATED(cv%data) .AND. cv%lalloc) THEN
  CALL ABOR1('Control vector lalloc but not associated')
ENDIF

RETURN
END SUBROUTINE check_cv

! ------------------------------------------------------------------

SUBROUTINE check_cv_cv(cv1,cv2)
TYPE(control_vector), INTENT(IN) :: cv1, cv2

IF (.NOT.(cv1%lalloc .AND. cv2%lalloc)) THEN
  CALL ABOR1('Control vectors not allocated')
ENDIF
IF (cv1.NEQV.cv2) THEN
  CALL ABOR1('Control vectors are incompatible')
ENDIF

IF ((cv1%nsmax/=cv2%nsmax) .OR. (cv1%nserr/=cv2%nserr) .OR. &
 &((cv1%nmsmax/=cv2%nmsmax).AND.(LELAM))) THEN
  CALL ABOR1('Control vectors have different resolution')
ENDIF

RETURN
END SUBROUTINE check_cv_cv

! ------------------------------------------------------------------

LOGICAL FUNCTION equiv_cv(cv1,cv2)
TYPE(control_vector), INTENT(IN) :: cv1
TYPE(control_vector), INTENT(IN) :: cv2
LOGICAL :: ll

ll = .true.
ll = ll .AND. (cv1%lmoderr.EQV.cv2%lmoderr)
ll = ll .AND. (cv1%ltovscv.EQV.cv2%ltovscv)
ll = ll .AND. (cv1%lam1d  .EQV.cv2%lam1d  )

ll = ll .AND. (cv1%ns2d == cv2%ns2d)
ll = ll .AND. (cv1%ns3d == cv2%ns3d)
ll = ll .AND. (cv1%ns1d == cv2%ns1d)
ll = ll .AND. (cv1%npara== cv2%npara)

equiv_cv=ll
END FUNCTION equiv_cv
  
! ------------------------------------------------------------------
  
LOGICAL FUNCTION nequiv_cv(cv1,cv2)
TYPE(control_vector), INTENT(IN) :: cv1
TYPE(control_vector), INTENT(IN) :: cv2
  
nequiv_cv = .NOT. equiv_cv(cv1,cv2)
  
END FUNCTION nequiv_cv
    
! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION dot_product_cv_cv(cv1,cv2)
TYPE (control_vector), INTENT(IN) :: cv1,cv2
REAL(KIND=JPRB) :: zz1,zz2,zz3,zz4,zz5

CALL check(cv1,cv2)
CALL dot_product_ctlvec(cv1,cv2,zz1,zz2,zz3,zz4,zz5,.false.)

dot_product_cv_cv=zz1+zz2+zz3+zz4+zz5

END FUNCTION dot_product_cv_cv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION dot_product_weight(cv1,cv2,cvw)
TYPE (control_vector), INTENT(IN) :: cv1,cv2,cvw
REAL(KIND=JPRB) :: zz1,zz2,zz3,zz4,zz5
TYPE (control_vector) :: zcv

IF (.NOT.LSYNCSTATS) CALL GSTATS(1933,0)
CALL check(cv1,cvw)
CALL check(cv2,cvw)

CALL ALLOCATE_CTLVEC(zcv,cvw)

zcv%data = cv1%data * cv2%data
IF (.NOT.LSYNCSTATS) CALL GSTATS(1933,1)
CALL dot_product_ctlvec(zcv,cvw,zz1,zz2,zz3,zz4,zz5,.false.)

CALL DEALLOCATE_CTLVEC(zcv)

dot_product_weight=zz1+zz2+zz3+zz4+zz5

END FUNCTION dot_product_weight

! ------------------------------------------------------------------

SUBROUTINE cv_sqnorm1(cv,pnorm)
TYPE (control_vector), INTENT(IN) :: cv
REAL(KIND=JPRB), INTENT(OUT) :: pnorm
REAL(KIND=JPRB) :: zz1,zz2,zz3,zz4,zz5

IF (.NOT.LSYNCSTATS) CALL GSTATS(1827,0)
CALL check(cv)
IF (.NOT.LSYNCSTATS) CALL GSTATS(1827,1)
CALL dot_product_ctlvec(cv,cv,zz1,zz2,zz3,zz4,zz5,.true.)

pnorm=zz1+zz2+zz3+zz4+zz5

END SUBROUTINE cv_sqnorm1

! ------------------------------------------------------------------

SUBROUTINE cv_sqnorm4(cv,pnorm1,pnorm2,pnorm3,pnorm4,pnorm5)
TYPE (control_vector), INTENT(IN) :: cv
REAL(KIND=JPRB), INTENT(OUT) :: pnorm1,pnorm2,pnorm3,pnorm4,pnorm5

IF (.NOT.LSYNCSTATS) CALL GSTATS(1827,0)
CALL check(cv)
IF (.NOT.LSYNCSTATS) CALL GSTATS(1827,1)
CALL dot_product_ctlvec(cv,cv,pnorm1,pnorm2,pnorm3,pnorm4,pnorm5,.true.)

END SUBROUTINE cv_sqnorm4

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION maxval_cv(cv)
TYPE (control_vector), INTENT(IN) :: cv
REAL(KIND=JPRB) :: zz

IF (.NOT.LSYNCSTATS) CALL GSTATS(256,0)
zz = MAXVAL(cv%data)
CALL MPL_ALLREDUCE(zz,'MAX')
maxval_cv=zz
IF (.NOT.LSYNCSTATS) CALL GSTATS(256,1)

END FUNCTION maxval_cv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION minval_cv(cv)
TYPE (control_vector), INTENT(IN) :: cv
REAL(KIND=JPRB) :: zz

IF (.NOT.LSYNCSTATS) CALL GSTATS(256,0)
zz = MINVAL(cv%data)
CALL MPL_ALLREDUCE(zz,'MIN')
minval_cv=zz
IF (.NOT.LSYNCSTATS) CALL GSTATS(256,1)

END FUNCTION minval_cv

! ------------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION sum_cv(cv)
TYPE (control_vector), INTENT(IN) :: cv
REAL(KIND=JPRB) :: zz

! At the moment, this function is only used to print diagnostics in
! m1qn3 if impres>=5 which is not the case in the IFS by default.
! It is NOT reproducible.

IF (.NOT.LSYNCSTATS) CALL GSTATS(256,0)
zz=SUM(cv%data(:))
CALL MPL_ALLREDUCE(zz,'SUM',LDREPROD=.false.)
sum_cv = zz
IF (.NOT.LSYNCSTATS) CALL GSTATS(256,1)

END FUNCTION sum_cv

! ------------------------------------------------------------------

END MODULE CONTROL_VECTORS
