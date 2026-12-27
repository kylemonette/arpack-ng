c-----------------------------------------------------------------------
c\BeginDoc
c
c\Name: dhapps
c
c\Description:
c  Given the Arnoldi factorization
c
c     A*V_{m} - V_{m}*H_{m} = r_{m}*e_{m}^T,   m = KEV+NP,
c
c  apply a thick restart that retains the KEV desired harmonic Ritz
c  vectors (see \Remarks), resulting in the Arnoldi factorization
c
c     A*VNEW_{k} - VNEW_{k}*HNEW_{k} = rnew_{k}*e_{k}^T,   k = KEV,
c
c  where HNEW_{k} is upper Hessenberg.
c
c\Usage:
c  call dhapps
c     ( N, KEV, NP, V, LDV, H, LDH, RESID, RNORM, TSCHUR, LDTSCHUR,
c       QSCHUR, LDQSCHUR, T )
c
c\Arguments
c  N       Integer.  (INPUT)
c          Problem size, i.e. dimension of matrix A.
c
c  KEV     Integer.  (INPUT)
c          Size of the updated factorization. The caller ensures that
c          the leading KEV by KEV block of TSCHUR does not split a
c          complex conjugate pair.
c
c  NP      Integer.  (INPUT)
c          Number of harmonic Ritz values being discarded.
c
c  V       Double precision N by (KEV+NP) array.  (INPUT/OUTPUT)
c          INPUT: V contains the current KEV+NP Arnoldi vectors.
c          OUTPUT: the updated Arnoldi vectors are in the first KEV
c          columns of V.
c
c  LDV     Integer.  (INPUT)
c          Leading dimension of V exactly as declared in the calling
c          program.
c
c  H       Double precision (KEV+NP) by (KEV+NP) array.  (OUTPUT)
c          The updated KEV by KEV upper Hessenberg matrix is in the
c          leading KEV by KEV submatrix.
c
c  LDH     Integer.  (INPUT)
c          Leading dimension of H exactly as declared in the calling
c          program.
c
c  RESID   Double precision array of length N.  (INPUT/OUTPUT)
c          INPUT: RESID contains the residual vector r_{m}.
c          OUTPUT: RESID is the updated residual vector rnew_{k}.
c
c  RNORM   Double precision scalar.  (INPUT)
c          B-norm of the input RESID.
c
c  TSCHUR  Double precision (KEV+NP) by (KEV+NP) array.  (INPUT)
c          Real Schur form of the matrix G of \Remarks 1, reordered so
c          that its leading KEV by KEV block holds the KEV desired
c          harmonic Ritz values. Only this block is referenced.
c
c  LDTSCHUR Integer.  (INPUT)
c          Leading dimension of TSCHUR exactly as declared in the
c          calling program.
c
c  QSCHUR  Double precision (KEV+NP) by (KEV+NP) array.  (INPUT)
c          Schur vectors corresponding to TSCHUR. Only the first KEV
c          columns are referenced.
c
c  LDQSCHUR Integer.  (INPUT)
c          Leading dimension of QSCHUR exactly as declared in the
c          calling program.
c
c  T       Double precision array of length KEV+NP.  (INPUT/OUTPUT)
c          INPUT: the translation vector T of \Remarks 1.
c          OUTPUT: overwritten.
c
c\EndDoc
c
c-----------------------------------------------------------------------
c
c\BeginLib
c
c\References:
c  1. Krylov-Schur and Implicit Restarting: A Bordered Hessenberg
c     Perspective, James Baglama, Kyle Monette, Vasilije Perovic,
c     (2026).
c  2. A Unified View of Arrowhead Matrix Transformations and Lanczos
c     Restarts, James Baglama, Kyle Monette, Vasilije Perovic, (2026).
c
c\Routines called:
c     dgehrd  LAPACK routine that reduces a general matrix to upper
c             Hessenberg form via Householder reflectors.
c     dorghr  LAPACK routine that generates the orthogonal matrix from
c             the reflectors of DGEHRD.
c     arscnd  ARPACK utility routine for timing.
c     dlaset  LAPACK matrix initialization routine.
c     dlacpy  LAPACK matrix copy routine.
c     dgemm   Level 3 BLAS routine for matrix-matrix multiplication.
c     dgemv   Level 2 BLAS routine for matrix vector multiplication.
c     dcopy   Level 1 BLAS that copies one vector to another.
c     daxpy   Level 1 BLAS that computes a vector triad.
c     dscal   Level 1 BLAS that scales a vector.
c     dlapy2  LAPACK routine to compute sqrt(x**2+y**2) carefully.
c     dnrm2   Level 1 BLAS that computes the norm of a vector.
c     dvout   ARPACK utility routine that prints vectors.
c
c\Remarks
c  1. The harmonic Ritz values are the eigenvalues of the m by m upper
c     Hessenberg matrix
c         G = H + RNORM*T*e_m^T,   T = RNORM*H^{-T}*e_m,
c     and A*V = V*G + RNORM*([V RESID/RNORM]*[-T; 1])*e_m^T.
c  2. The (KEV+1) by (KEV+1) bordered matrix
c         D = | TSCHUR(1:KEV,1:KEV)      0 |
c             | RNORM*QSCHUR(m,1:KEV)    0 |
c     is rotated by 180 degrees and transposed, then reduced to upper
c     Hessenberg form by DGEHRD. After rotating back, D = Qd*Hd*Qd^T
c     with Qd(KEV+1,KEV+1) = 1. Let BETAK = Hd(KEV+1,KEV) and
c     X = QSCHUR(:,1:KEV)*Qd(1:KEV,1:KEV).
c  3. With C = X^T*T and TSTAR = T - X*C,
c         VNEW = V*X,   HNEW = Hd(1:KEV,1:KEV) - BETAK*C*e_k^T,
c         rnew = BETAK*(RESID/RNORM - V*TSTAR).
c     TSTAR is projected twice, since one projection loses
c     orthogonality when ||T|| is large.
c
c\EndLib
c
c-----------------------------------------------------------------------
c
      subroutine dhapps
     &   ( n, kev, np, v, ldv, h, ldh, resid, rnorm, tschur, ldtschur,
     &     qschur, ldqschur, t )
c
c     %----------------------------------------------------%
c     | Include files for debugging and timing information |
c     %----------------------------------------------------%
c
      include   'debug.h'
      include   'stat.h'
c
c     %------------------%
c     | Scalar Arguments |
c     %------------------%
c
      integer    kev, ldh, ldqschur, ldtschur, ldv, n, np
      Double precision
     &           rnorm
c
c     %-----------------%
c     | Array Arguments |
c     %-----------------%
c
      Double precision
     &           h(ldh,kev+np), qschur(ldqschur,kev+np), resid(n),
     &           t(kev+np), tschur(ldtschur,kev+np), v(ldv,kev+np)
c
c     %------------%
c     | Parameters |
c     %------------%
c
      Double precision
     &           one, zero
      parameter (one = 1.0D+0, zero = 0.0D+0)
c
c     %--------------------------------------------------%
c     | V is updated in blocks of ROWBLK rows, or in one |
c     | block when N*KP is at most SMALLSZ.              |
c     %--------------------------------------------------%
c
      integer    rowblk, smallsz
      parameter (rowblk = 1024, smallsz = 1048576)
c
c     %---------------%
c     | Local Scalars |
c     %---------------%
c
      integer    i, j, kplusp, kp, msglvl, houseinfo, lwork, bsz,
     &           nrow, ldbuf
      Double precision
     &           betak, qwork(1)
c
c     %-----------------------%
c     | Local Arrays          |
c     %-----------------------%
c
      Double precision
     &           dflip(kev+1,kev+1), tau(kev), qk(kev,kev),
     &           xk(kev+np,kev+1), c(kev)
      Double precision, allocatable, save :: housework(:), vbuf(:,:)
c
c     %----------------------%
c     | External Subroutines |
c     %----------------------%
c
      external   dcopy, daxpy, dscal, dlaset, dlacpy, dgemm,
     &           dgemv, dgehrd, dorghr, arscnd, dvout
c
c     %--------------------%
c     | External Functions |
c     %--------------------%
c
      Double precision
     &           dlapy2, dnrm2
      external   dlapy2, dnrm2
c
c     %-----------------------%
c     | Executable Statements |
c     %-----------------------%
c
c     %-------------------------------%
c     | Initialize timing statistics  |
c     | & message level for debugging |
c     %-------------------------------%
c
      call arscnd (t0)
      msglvl = mnapps
c
      kplusp = kev + np
      kp = kev + 1
c
c     %-----------------------------------------------%
c     | Quick return if there are no values to remove |
c     %-----------------------------------------------%
c
      if (np .eq. 0) go to 9000
c
c     %-------------------------------------------------%
c     | Workspace query for DGEHRD and DORGHR, with     |
c     | 8*KP as a floor.                                |
c     %-------------------------------------------------%
c
      call dgehrd (kp, 1, kp, dflip, kp, tau, qwork, -1, houseinfo)
      lwork = int(qwork(1))
      call dorghr (kp, 1, kp, dflip, kp, tau, qwork, -1, houseinfo)
      lwork = max(lwork, int(qwork(1)), 8*kp)
      if (allocated(housework)) then
         if (size(housework) .lt. lwork) deallocate (housework)
      end if
      if (.not. allocated(housework)) allocate (housework(lwork))
c
c     %--------------------------------------------------------%
c     | DFLIP is D of \Remarks 2 rotated by 180 degrees and    |
c     | transposed: DFLIP(i,j) = D(kp+1-j,kp+1-i). Its first   |
c     | row is zero and its first column holds the last row of |
c     | RNORM*QSCHUR(:,1:KEV) in reverse order.                |
c     %--------------------------------------------------------%
c
      call dlaset ('All', 1, kp, zero, zero, dflip, kp)
      do 10 i = 2, kp
         dflip(i,1) = rnorm * qschur(kplusp, kp+1-i)
   10 continue
      do 30 j = 2, kp
         do 20 i = 2, kp
            dflip(i,j) = tschur(kp+1-j, kp+1-i)
   20    continue
   30 continue
c
c     %---------------------------------------------------------%
c     | Reduce DFLIP to upper Hessenberg form, and rotate back  |
c     | to obtain the new KEV by KEV upper Hessenberg H and     |
c     | BETAK = Hd(KEV+1,KEV). These are read from entries on   |
c     | or above the subdiagonal of DFLIP, before DORGHR        |
c     | overwrites DFLIP with the orthogonal factor, from which |
c     | Qd(1:KEV,1:KEV) is then read.                           |
c     %---------------------------------------------------------%
c
      call dgehrd (kp, 1, kp, dflip, kp, tau, housework, lwork,
     &             houseinfo)
c
      if (kev .gt. 2) then
         call dlaset ('Lower', kev-2, kev-2, zero, zero, h(3,1), ldh)
      end if
      do 50 j = 1, kev
         do 40 i = 1, min(j+1,kev)
            h(i,j) = dflip(kp+1-j, kp+1-i)
   40    continue
   50 continue
      betak = dflip(2,1)
c
      call dorghr (kp, 1, kp, dflip, kp, tau, housework, lwork,
     &             houseinfo)
c
      do 60 j = 1, kev
         call dcopy (kev, dflip(2,kp+1-j), -1, qk(1,j), 1)
   60 continue
c
c     %------------------------------------------------------%
c     | The first KEV columns of XK are X of \Remarks 2.     |
c     %------------------------------------------------------%
c
      call dgemm ('N', 'N', kplusp, kev, kev, one, qschur, ldqschur,
     &            qk, kev, zero, xk, kplusp)
c
c     %------------------------------------------------------%
c     | Translate back (\Remarks 3): T is overwritten by     |
c     | TSTAR, projected twice, and only the last column of  |
c     | H changes. Column KP of XK is -BETAK*TSTAR.          |
c     %------------------------------------------------------%
c
      do 65 i = 1, 2
         call dgemv ('T', kplusp, kev, one, xk, kplusp, t, 1, zero,
     &               c, 1)
         call dgemv ('N', kplusp, kev, -one, xk, kplusp, c, 1, one,
     &               t, 1)
         call daxpy (kev, -betak, c, 1, h(1,kev), 1)
   65 continue
      call dcopy (kplusp, t, 1, xk(1,kp), 1)
      call dscal (kplusp, -betak, xk(1,kp), 1)
c
c     %------------------------------------------------------%
c     | RESID = BETAK*(RESID/RNORM - V*TSTAR). RESID is      |
c     | scaled here, and V*XK(:,KP) is added below.          |
c     %------------------------------------------------------%
c
      if (rnorm .gt. zero) then
         call dscal (n, betak/rnorm, resid, 1)
      else
         call dscal (n, zero, resid, 1)
      end if
c
c     %-------------------------------------------------------%
c     | Rows of V*XK depend only on the same rows of V, so V  |
c     | and RESID are updated one block of rows at a time and |
c     | only a BSZ by KP buffer is needed.                    |
c     %-------------------------------------------------------%
c
      if (n .le. smallsz/kp) then
         bsz = n
      else
         bsz = rowblk
      end if
      if (allocated(vbuf)) then
         if (size(vbuf,1) .lt. bsz .or. size(vbuf,2) .lt. kp)
     &      deallocate (vbuf)
      end if
      if (.not. allocated(vbuf)) allocate (vbuf(bsz,kp))
      ldbuf = size(vbuf,1)
      do 70 i = 1, n, bsz
         nrow = min(bsz, n-i+1)
         call dgemm ('N', 'N', nrow, kp, kplusp, one, v(i,1), ldv,
     &               xk, kplusp, zero, vbuf, ldbuf)
         call daxpy (nrow, one, vbuf(1,kp), 1, resid(i), 1)
         call dlacpy ('All', nrow, kev, vbuf, ldbuf, v(i,1), ldv)
   70 continue
c
      if (msglvl .gt. 1) then
         call dvout (logfil, 1,
     &        [abs(betak)*dlapy2 (one, dnrm2 (kplusp, t, 1))], ndigit,
     &        '_happs: updated residual norm')
      end if
c
      call arscnd (t1)
      tnapps = tnapps + (t1 - t0)
c
 9000 continue
      return
c
c     %---------------%
c     | End of dhapps |
c     %---------------%
c
      end
