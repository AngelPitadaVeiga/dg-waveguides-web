function [x, iter] = pcg_cols(A, b, x0, prec, tol)
%
% Preconditioned conjugate gradient method for A x = b, with A symmetric and
% positive definite, given as a matrix or a function handle, and the
% preconditioner prec, a function handle, column by column (for the implicit
% system of li_step_2D_star), as cg_inner of
% li_step_2D_varstar: each column stops when the Euclidean norm of its
% residual b - A x is below tol times that of b.
%
%   [x, iter] = pcg_cols(A, b, x0, prec, tol)
%
% iter: iterations of the column that takes the most

    if isnumeric(A)
        A = @(y) A*y;
    end
    maxit = 10000;
    x = x0;
    r = b - A(x);
    p = zeros(size(b));
    oldrho = ones(1, size(b, 2));
    nb  = vecnorm(b);
    act = find(vecnorm(r) > tol*nb);
    iter = 0;
    while ~isempty(act) && iter < maxit
        z    = prec(r(:, act));
        rho  = sum(r(:, act).*z, 1);
        beta = rho./oldrho(act);
        oldrho(act) = rho;
        p(:, act) = z + beta.*p(:, act);
        q = A(p(:, act));
        alpha = rho./sum(p(:, act).*q, 1);
        x(:, act) = x(:, act) + alpha.*p(:, act);
        r(:, act) = r(:, act) - alpha.*q;
        act = act(vecnorm(r(:, act)) > tol*nb(act));
        iter = iter + 1;
    end
    if iter >= maxit
        warning('pcg_cols:convergence', 'maximum number of iterations (%d) reached', maxit);
    end

end
