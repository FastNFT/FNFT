/*
* This file is part of FNFT.  
*                                                                  
* FNFT is free software; you can redistribute it and/or
* modify it under the terms of the version 2 of the GNU General
* Public License as published by the Free Software Foundation.
*
* FNFT is distributed in the hope that it will be useful,
* but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
* GNU General Public License for more details.
*                                                                      
* You should have received a copy of the GNU General Public License
* along with this program. If not, see <http://www.gnu.org/licenses/>.
*
* Contributors:
* Fabian Fischer (Hiwi KIT) 2026
* Sander Wahls (KIT) 2026
*/

// This example demonstrates the use of the function fnft_kdvv_inverse, which
// implements the inverse nonlinear Fourier transform with respect to the
// Korteweg-de Vries equation with vanishing boundary conditions (currently
// for discrete spectrum only).

#include <stdio.h>

#include "fnft_kdvv_inverse.h"
#include "fnft__errwarn.h"
#include "fnft__misc.h"

#define K 5     // number of bound states to add

int main()
{
    FNFT_INT ret_code = FNFT_SUCCESS;
   
    // The types FNFT_UINT, FNFT_INT, FNFT_REAL and FNFT_COMPLEX are defined
    // in the header fnft_numtypes.h

    /** Step 1: Setup the nonlinear spectrum **/ 

    // Five desired bound states and norming constants
    // - bound states have to be positive, purely imaginary numbers
    // - bound states have to be in descending order
    // - every norming constants belong to the bound state at the same index
    // - the signs of the norming constants have to alternate regarding the order
    //   of bound states. The norming constant of the biggest bound state has to be positive.
    FNFT_COMPLEX bound_states[K] = { I*5.0, I*4.0, I*3.0, I*2.0, I*1.0 };
    FNFT_COMPLEX norming_constants[K] = { 1e5, -1e-2, 1e0, -1e3, 1e1 };

    // The current implementation of fnft_kdvv_inverse inverts only discrete spectrum.
    // We therefore set
    FNFT_UINT M = 0;
    FNFT_COMPLEX * contspec = NULL;
    FNFT_REAL * XI = NULL;

    /** Step 2: Allocated memory for the result (i.e. the corresponding time-domain signal) **/

    FNFT_UINT D = 32;                    // Number of samples of the computed output
    FNFT_REAL T[2] = {-10.0, 10.0};      // Time interval for which the output is computed
    
    FNFT_COMPLEX * q = malloc(D * sizeof(FNFT_COMPLEX));
    if (q == NULL) {
        ret_code = FNFT_EC_NOMEM;
        goto leave_fun;
    }

    /** Step 3: Compute the inverse nonlinear Fourier transform of the vanishing KdV equation **/ 
    ret_code = fnft_kdvv_inverse(M, contspec, XI, K, bound_states, norming_constants, D, q, T, NULL);
    if (ret_code != FNFT_SUCCESS) {
        goto leave_fun;
    }

    /** Step 4: Print the inputs and the result **/
    printf("Discrete spectrum:\n");
    for (FNFT_UINT i=0; i<K; i++) {
        printf("  bound_state[%u] \t= %g + %gI\n",
            (unsigned int)i,
            (double)FNFT_CREAL(bound_states[i]),
            (double)FNFT_CIMAG(bound_states[i])
        );
    }
    for (FNFT_UINT i=0; i<K; i++) {
        printf("  norming_constants[%u] \t= %g + %gI\n",
            (unsigned int)i,
            (double)FNFT_CREAL(norming_constants[i]),
            (double)FNFT_CIMAG(norming_constants[i])
        );
    }

    printf("Continuous spectrum:\n  Zero, other cases are currently not supported.\n");


    printf("Time-domain signal:\n");
    const FNFT_REAL eps_t = (T[1] - T[0])/(D-1);
    for (FNFT_UINT i=0; i<D; i++) {
        const FNFT_REAL t = T[0] + (FNFT_REAL)i*eps_t;
        printf("  q(t=%f) \t= %g + %gI\n",
            t,
            (double)FNFT_CREAL(q[i]),
            (double)FNFT_CIMAG(q[i])
        );
    }

    /** Step 5: Free memory and return **/

leave_fun:
    free(q);

    if (ret_code != FNFT_SUCCESS) {
        printf("An error occured!\n");
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
