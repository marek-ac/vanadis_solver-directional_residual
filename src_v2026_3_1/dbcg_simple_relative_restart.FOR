      subroutine dbcg_simple(n,b,x,tol,itmax,iter,err,bb,iss,
     &                       diag,nax,nay,naz,bc_dirichlet,istat)
c=======================================================================
c  CPU BiCG/Jacobi with relative breakdown detection and restart.
c  ADAPTATION 2026-12-27: same interface and EbE operators.
c
c  ISTAT = 0  converged (explicit residual checked)
c          1  convergence not reached / explicit residual > tol
c          2  invalid/zero Jacobi diagonal
c          3  BiCG breakdown denominator
c          4  non-finite arithmetic detected
c
c  Matrix and Jacobi operator unchanged. Restart from true residual.
c=======================================================================
         implicit none
         integer*4 n,iter,itmax,nax,nay,naz,i,istat
         integer*4 nrestart,max_restart
         integer*4 bc_dirichlet(*)
         integer*4 iss((nax-1)*(nay-1)*(naz-1),8)
         real*8 tol,err,b(*),bb(*),diag(*),x(*)
         real*8 ak,akden,bk,bkden,bknum,bnrm,rnrm
         real*8 norm_a,norm_b,rel_dot,denom
         real*8 break_rel,diag_tol
         real*8, allocatable :: p(:),pp(:),r(:),rr(:),z(:),zz(:)
         logical finite8,first_iter

c--- RELATIVE MODIFICATION: threshold for normalized inner products.
         break_rel = epsilon(1.0d0)
c--- RESTART MODIFICATION: maximum per linear system.
         max_restart = 10
         nrestart = 0
c--- Original independent Jacobi diagonal safeguard retained.
         diag_tol = 1.0d-30
         iter = 0
         err = 0.0d0
         istat = 0

         allocate(p(n),pp(n),r(n),rr(n),z(n),zz(n))

         do i = 1, n
            if (.not.finite8(diag(i)) .or.
     &          dabs(diag(i)).le.diag_tol) then
               istat = 2
               err = huge(1.0d0)
               return
            endif
         enddo

c--- Compute the actual initial residual.
         call matvec_0(x,r,iss,bb,nax,nay,naz,bc_dirichlet)
         do i = 1, n
            r(i) = b(i)-r(i)
            rr(i) = r(i)
         enddo

c--- RELATIVE MODIFICATION: use Euclidean norms and no absolute
c    RHS cutoff. For a homogeneous system normalize by the initial
c    residual, unless the initial solution is already exact.
         bnrm = norm2(b(1:n))
         rnrm = norm2(r)
         if (.not.finite8(bnrm).or..not.finite8(rnrm))
     &      goto 9100
         denom = bnrm
         if (denom.eq.0.0d0) denom = rnrm
         if (denom.eq.0.0d0) return
         err = rnrm/denom
         if (.not.finite8(err)) goto 9100
         if (err.le.tol) return

c--- RESTART MODIFICATION: start/restart the BiCG recurrence.
c    r is the explicit residual here, x is retained.
1000     continue
         rr = r
         call msolve(n,r,z,diag)
         call mtsolve(n,rr,zz,diag)
         bkden = 0.0d0
         first_iter = .true.

c--- iter counts all attempted iterations, including breakdowns.
         do while (iter.lt.itmax)
            iter = iter+1

c--- rho = (M^{-1} r, rr)
            bknum = 0.0d0
            do i = 1, n
               bknum = bknum + z(i)*rr(i)
            enddo
            if (.not.finite8(bknum)) goto 9100

c--- RELATIVE MODIFICATION: |rho|/(||z||*||rr||).
c    Divide by the larger norm first; do not form the norm product.
            norm_a = norm2(z)
            norm_b = norm2(rr)
            if (.not.finite8(norm_a).or..not.finite8(norm_b))
     &         goto 9100
            rel_dot = 0.0d0
            if (norm_a.gt.0.0d0.and.norm_b.gt.0.0d0) then
               rel_dot = dabs(bknum)/dmax1(norm_a,norm_b)
     &                             /dmin1(norm_a,norm_b)
            endif
            if (.not.finite8(rel_dot)) goto 9100
            if (rel_dot.le.break_rel) then
               print *, 'BiCG rho near breakdown: ',iter,rel_dot
               istat = 3
               goto 9000
            endif

            if (first_iter) then
               do i = 1, n
                  p(i) = z(i)
                  pp(i) = zz(i)
               enddo
            else
c--- Previous rho was checked when computed in the previous step.
               if (bkden.eq.0.0d0) then
                  istat = 3
                  goto 9000
               endif
               bk = bknum/bkden
               if (.not.finite8(bk)) goto 9100
               do i = 1, n
                  p(i) = z(i) + bk*p(i)
                  pp(i) = zz(i) + bk*pp(i)
               enddo
            endif
            bkden = bknum
            first_iter = .false.

            call matvec_0(p,z,iss,bb,nax,nay,naz,bc_dirichlet)

c--- sigma = (A p, pp)
            akden = 0.0d0
            do i = 1, n
               akden = akden + z(i)*pp(i)
            enddo
            if (.not.finite8(akden)) goto 9100

c--- RELATIVE MODIFICATION: |sigma|/(||A p||*||pp||).
            norm_a = norm2(z)
            norm_b = norm2(pp)
            if (.not.finite8(norm_a).or..not.finite8(norm_b))
     &         goto 9100
            rel_dot = 0.0d0
            if (norm_a.gt.0.0d0.and.norm_b.gt.0.0d0) then
               rel_dot = dabs(akden)/dmax1(norm_a,norm_b)
     &                             /dmin1(norm_a,norm_b)
            endif
            if (.not.finite8(rel_dot)) goto 9100
            if (rel_dot.le.break_rel) then
               print *, 'BiCG sigma near breakdown: ',iter,rel_dot
               istat = 3
               goto 9000
            endif

            ak = bknum/akden
            if (.not.finite8(ak)) goto 9100

            do i = 1, n
               x(i) = x(i) + ak*p(i)
               r(i) = r(i) - ak*z(i)
            enddo

            call mttvec_0(pp,zz,iss,bb,nax,nay,naz,bc_dirichlet)
            do i = 1, n
               rr(i) = rr(i) - ak*zz(i)
            enddo

c--- Test the recursive residual before preparing next directions.
            rnrm = norm2(r)
            if (.not.finite8(rnrm)) goto 9100
            err = rnrm/denom
            if (.not.finite8(err)) goto 9100
            if (err.le.tol) then
               istat = 1
               goto 9000
            endif

            call msolve(n,r,z,diag)
            call mtsolve(n,rr,zz,diag)

         enddo

         istat = 1

c--- RESTART MODIFICATION: recompute true residual on breakdown,
c    provisional convergence, or exhaustion of the iteration budget.
c    If not converged, permit a bounded restart with x unchanged.
9000     continue
         call matvec_0(x,z,iss,bb,nax,nay,naz,bc_dirichlet)
         do i = 1, n
            r(i) = b(i)-z(i)
         enddo
         rnrm = norm2(r)
         if (.not.finite8(rnrm)) goto 9100
         err = rnrm/denom
         if (.not.finite8(err)) goto 9100
         if (err.le.tol) then
            istat = 0
            return
         endif
         if (iter.ge.itmax.or.nrestart.ge.max_restart) then
            print *, 'BiCG true residual above tolerance: ',err
            print *, 'BiCG restarts used: ',nrestart
            return
         endif

c--- RESTART MODIFICATION: keep the current x, reset shadow residual,
c    search directions and rho history. denom stays unchanged.
         nrestart = nrestart+1
         print *, 'BiCG restart ',nrestart,' at iter ',iter,
     &            ' true residual = ',err
         istat = 0
         goto 1000

9100     continue
         istat = 4
         err = huge(1.0d0)
         return
      end
