!> \file
!> \brief Compute the cylindrical components of the magnetic field due to external coils
!>        by tensor cubic interpolation of the \c mgrid file.

!> \brief Compute the cylindrical components of the magnetic field due to external coils.
!>        by tensor cubic interpolation of the \c mgrid file.
!>
!> @param rad \f$R\f$ at which to evaluate the external magnetic field
!> @param zee \f$Z\f$ at which to evaluate the external magnetic field
!> @param brvac cylindrical component of external magnetic field \f$B^R\f$
!> @param bpvac cylindrical component of external magnetic field \f$B^\varphi\f$
!> @param bzvac cylindrical component of external magnetic field \f$B^Z\f$
SUBROUTINE becoil(rad, zee, brvac, bpvac, bzvac)

  ! USE vparams, ONLY: nthreed
  USE vacmod
  USE mgrid_mod, ONLY: nr0b, np0b, nz0b, rminb, zminb, rmaxb, zmaxb, delrb, delzb

  use json

  IMPLICIT NONE

  REAL(rprec), DIMENSION(nuv2), INTENT(in) :: rad, zee
  REAL(rprec), DIMENSION(nr0b,nz0b,np0b), INTENT(in) :: brvac, bpvac, bzvac

  CHARACTER(LEN=50), PARAMETER :: warning = 'Plasma Boundary exceeded Vacuum Grid Size'

  INTEGER, SAVE :: icount = 0
  INTEGER :: i, kv, ir, jz, a, b, c, nr, nz
  REAL(rprec) :: rad0, zee0, ri, zj, pr, qz, w
  REAL(rprec) :: wr(4), wz(4)

  ! DETERMINE THE CYLINDRICAL COMPONENTS OF THE EXTERNAL
  ! MAGNETIC FIELD (BR, BP, BZ) AT A FIXED PHI PLANE BY
  ! USING TENSOR LAGRANGE INTERPOLATION ON UP TO FOUR NODES PER AXIS
  !
  ! BRVAC, BPVAC, BZVAC: CYLINDRICAL COMPONENTS OF VACUUM B-FIELD
  !                      STORED ON R, Z, PHI GRID
  !
  ! RAD, ZEE:            ARRAY OF R, Z VALUES (ON FLUX SURFACE)
  !                      AT WHICH B-FIELD IS TO BE DETERMINED

!   if (icount .eq. 0) then
!     ! dump MGRID contents to text file for comparison with re-created file
!
!     call open_dbg_out("mgrid.json")
!
!     call add_int("nr0b", nr0b)
!     call add_int("nz0b", nz0b)
!     call add_int("np0b", np0b)
!
!     call add_real_3d("brvac", nr0b, nz0b, np0b, brvac)
!     call add_real_3d("bpvac", nr0b, nz0b, np0b, bpvac)
!     call add_real_3d("bzvac", nr0b, nz0b, np0b, bzvac)
!
!     call close_dbg_out()
!   end if

  icount = icount + 1

  DO i = 1, nuv2

     ! CHECK THAT BOUNDARY POINTS ARE INSIDE VACUUM GRID.
     ! IF NOT, SET THEM EQUAL TO LARGEST (OR SMALLEST) VACUUM GRID POINTS
     rad0 = MIN(rad(i), rmaxb)
     rad0 = MAX(rad0,   rminb)
     zee0 = MIN(zee(i), zmaxb)
     zee0 = MAX(zee0,   zminb)

     ! DETERMINE PHI-PLANE, KV (MUST LIE IN FIRST FIELD PERIOD)
     kv = 1 + MOD(i - 1,nv)

     ! Axi-symmetric special case
     kv = MIN (kv, np0b)

     ! Tensor Lagrange interpolation on at most four nodes in each direction.
     nr = MIN(4, nr0b)
     nz = MIN(4, nz0b)
     pr = (rad0 - rminb)/delrb
     qz = (zee0 - zminb)/delzb
     ir = MAX(1, MIN(INT(pr), nr0b - nr + 1))
     jz = MAX(1, MIN(INT(qz), nz0b - nz + 1))
     pr = pr - (ir - 1)
     qz = qz - (jz - 1)
     wr = 0
     wz = 0
     DO a = 1, nr
        wr(a) = 1
        DO c = 1, nr
           IF (a /= c) wr(a) = wr(a)*(pr - (c - 1))/(a - c)
        END DO
     END DO
     DO b = 1, nz
        wz(b) = 1
        DO c = 1, nz
           IF (b /= c) wz(b) = wz(b)*(qz - (c - 1))/(b - c)
        END DO
     END DO
     brad(i) = 0
     bphi(i) = 0
     bz(i) = 0
     DO b = 1, nz
        DO a = 1, nr
           w = wr(a)*wz(b)
           brad(i) = brad(i) + w*brvac(ir+a-1,jz+b-1,kv)
           bphi(i) = bphi(i) + w*bpvac(ir+a-1,jz+b-1,kv)
           bz(i) = bz(i) + w*bzvac(ir+a-1,jz+b-1,kv)
        END DO
     END DO

  END DO

  IF (MOD(icount,25).eq.0) THEN
     ! PRINT INFO IF R, Z OUT OF BOX
     i = 0
     rad0 = MAXVAL(rad)
     zee0 = MAXVAL(zee)
     IF (rad0 .gt. rmaxb) i = 1
     IF (zee0 .gt. zmaxb) i = i + 2
     ri   = MINVAL(rad)
     zj   = MINVAL(zee)
     IF (ri .lt. rminb) i = i + 4
     IF (zj .lt. zminb) i = i + 8
     IF (i .ne. 0) THEN
        PRINT *, warning
        ! WRITE (nthreed, *) warning
        IF (i/8 .ne. 0) PRINT *,' zmin = ', zj
        i = MOD(i,8)
        IF (i/4 .ne. 0) PRINT *,' rmin = ', ri
        i = MOD(i,4)
        IF (i/2 .ne. 0) PRINT *,' zmax = ', zee0
        i = MOD(i,2)
        IF (i .ne. 0) PRINT *,' rmax = ', rad0
     END IF
  ENDIF

END SUBROUTINE becoil
