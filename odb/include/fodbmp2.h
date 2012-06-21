#if INT_VERSION == 4

#define GEN_TYPE          INTEGER_M
#define GEN_MSGTYPE       1
#define GEN_XCHANGE2       ODBMP_iexchange2
#define GEN_XCHANGE2_NAME 'ODBMP_iexchange2'

#elif REAL_VERSION == 4

#define GEN_TYPE          REAL_M
#define GEN_MSGTYPE       4
#define GEN_XCHANGE2       ODBMP_rexchange2
#define GEN_XCHANGE2_NAME 'ODBMP_rexchange2'

#elif REAL_VERSION == 8

#define GEN_TYPE          REAL_B
#define GEN_MSGTYPE       8
#define GEN_XCHANGE2       ODBMP_dexchange2
#define GEN_XCHANGE2_NAME 'ODBMP_dexchange2'

#else

#error No datatype given

#endif

#if defined(INT_VERSION) || defined(REAL_VERSION)

SUBROUTINE GEN_XCHANGE2 &
    &(to, nlastrow, &
    &from, nrows, ncols, &
    &takethis)
USE MPL_MODULE
implicit none

INTEGER_M, intent(in)  :: nrows(:), ncols
INTEGER_M, intent(out) :: nlastrow
GEN_TYPE, intent(out)  :: to(:,0:)
GEN_TYPE, intent(in)   :: from(:,0:)
logical , intent(in)   :: takethis(0:)

INTEGER_M :: ldimto, ldimfrom
INTEGER_M :: j

ldimto   = size(to, dim=1)
ldimfrom = size(from, dim=1)

nlastrow = sum(nrows(:))

COLUMN_LOOP: do j=0,ncols
  if (j > 0 .and. .not. takethis(j)) cycle COLUMN_LOOP ! Always take col#0, however!
  CALL mpl_allgather(from(1:nrows(ODBMP_myproc),j), to(1:nlastrow,j), nrows, &
                     cdstring= GEN_XCHANGE2_NAME )
enddo COLUMN_LOOP

END SUBROUTINE GEN_XCHANGE2

#ifndef NO_UNDEF
#undef GEN_TYPE
#undef GEN_MSGTYPE
#undef GEN_XCHANGE2
#undef GEN_XCHANGE2_NAME
#endif

#endif
