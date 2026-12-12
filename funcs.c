#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdbool.h>
#include "params.h"
#include "common.h"

void initialize()
{
    int i;
    int n;
    
    // Grid variables
    NSIDE = (int) (L/MAXR); // MAXR is the target dl
    NUMCELL = NSIDE * NSIDE;
    dl = L / NSIDE;
    invdl = 1. / dl;
    MAXINCELL = (int) (2 * NUMPART / NUMCELL); // Conservative estimate; NUMPART / NUMCELL is avg disks in cell and use 2x to be safe
    MAXNEIGHBORS = MAXINCELL * 9;
    
    // Dynamic memory allocation
    x = (double *) malloc(sizeof(double) * NUMPART);
    y = (double *) malloc(sizeof(double) * NUMPART);
    r = (double *) malloc(sizeof(double) * NUMPART);
    vx = (double *) malloc(sizeof(double) * NUMPART);
    vy = (double *) malloc(sizeof(double) * NUMPART);
    wz = (double *) malloc(sizeof(double) * NUMPART);
    sxy = (double *) malloc(sizeof(double) * NUMPART);
    rigid = (int *) malloc(sizeof(int) * NUMPART);
    fmags = (double *) malloc(sizeof(double) * 2 * NUMPART);
    fnmags = (double *) malloc(sizeof(double) * 2 * NUMPART);
    ftmags = (double *) malloc(sizeof(double) * 2 * NUMPART);
    fdisks = (int **) malloc(sizeof(int *) * 2 * NUMPART);
    type = (int *) malloc(sizeof(int) * NUMPART);
    numcon = (int *) malloc(sizeof(int) * NUMPART);
    cellpop = (int *) malloc(sizeof(int) * NUMCELL);
    cells_to_check = (int *) malloc(sizeof(int) * 9);
    neighbors = (int *) malloc(sizeof(int) * MAXNEIGHBORS);
    celldisks = (int **) malloc(sizeof(int *) * NUMCELL);
    whichcon = (int **) malloc(sizeof(int *) * NUMPART);
    fconn = (double ***) malloc(sizeof(double **) * NUMPART);
    fconnmag = (double **) malloc(sizeof(double *) * NUMPART);
    stress_strain = (double **) malloc(sizeof(double *) * MAXSTEPS);
    
    for (n = 0; n < NUMPART; n++)
    {
        whichcon[n] = (int *) malloc(sizeof(int) * MAXCON);
        fconnmag[n] = (double *) malloc(sizeof(double) * MAXCON);
        fconn[n] = (double **) malloc(sizeof(double *) * MAXCON);
        
        for (i = 0; i < MAXCON; i++)
        {
            fconn[n][i] = (double *) malloc(sizeof(double) * 4);
        }
    }
    
    for (n = 0; n < 2 * NUMPART; n++)
    {
        fdisks[n] = (int *) malloc(sizeof(int) * 2);
    }
    
    for (n = 0; n < NUMCELL; n++)
    {
        celldisks[n] = (int *) malloc(sizeof(int) * MAXINCELL);
    }
    
    for (i = 0; i < MAXSTEPS; i++)
    {
        stress_strain[i] = (double *) malloc(sizeof(double) * 2);
    }
}

void print_key_params()
{
    fprintf(stderr, "NUMPART\t%d\n", NUMPART);
    fprintf(stderr, "PHI\t%lf\n", DENSITY);
    fprintf(stderr, "L\t%lf\n", L);
}

// Get magnitude given vector components
double mag(double a, double b)
{
    return sqrt(a * a + b * b);
}

int min(int a, int b)
{
    if(a < b)
        return a;
    else
        return b;
}

int max(int a, int b)
{
    if(a > b)
        return a;
    else
        return b;
}

double mean(double *array, int size)
{
    int i;
    double avg;
    
    avg = 0.;
    
    for(i = 0; i < size; i++)
    {
        avg += array[i];
    }
        
    avg /= size;
        
    return avg;
}

// "avg" and "n" are the previous values
void run_avg(double *avg, int *n, double next_x)
{
    double m; // m is number of data points as a double
    
    m = (double) *n;
    
    *avg = *avg * ( m / ( m + 1 ) ) + ( next_x / ( m + 1 ) );
    *n = *n + 1;
}

double var(double *array, int size)
{
    int i;
    double avg, avg2, val, variance;
    
    avg = 0.;
    avg2 = 0.;
    
    for(i = 0; i < size; i++)
    {
        val = array[i];
        avg += val;
        avg2 += val * val;
    }
        
    avg /= size;
    avg2 /= size;
    variance = avg2 - avg * avg;
        
    return variance;
}


void LEBC(double *x_val, double *y_val)
{
    *x_val -= tilt * lround(*y_val / L);
    *x_val -= L * lround(*x_val / L);
    *y_val -= L * lround(*y_val / L);
}


double dist(int p1, int p2)
{
    double d, dx, dy;
    
    dx = x[p1] - x[p2];
    dy = y[p1] - y[p2];
        
    LEBC(&dx, &dy);
        
    d = mag(dx, dy);
        
    return d;
}


void assign_to_cells()
{
    int i;
    int nx;
    int ny;
    int cell;
    
    for (i = 0; i < NUMCELL; i++)
        
        cellpop[i] = 0;
        
    for(i = 0; i < NUMPART; i++)
    {
        LEBC(&x[i], &y[i]);
        
        nx = (int) ( (x[i] + 0.5 * L) * invdl );
        ny = (int) ( (y[i] + 0.5 * L) * invdl );
        
        cell = nx + NSIDE * ny;
        celldisks[cell][cellpop[cell]] = i;
        cellpop[cell]++;
    }
}


// Get the number of frames for a position or velocity file
int pv_frames(char *file)
{
    int numlines, frames, blocksize;
    char line[BUFF];
    char temp[BUFF];
    
    blocksize = NUMPART + 2;
    
    // Use wc to get number of lines in file
    sprintf(temp, "tmp_%d", getpid());
    sprintf(command, "wc -l %s > %s", file, temp);
    system(command);
    
    tmpstream = fopen(temp, "r");
    fgets(line, sizeof(line), tmpstream);
    sscanf(line, "%d", &numlines);
    fclose(tmpstream);
    
    sprintf(command, "rm %s", temp);
    system(command);
    
    frames = numlines / blocksize;
    
    return frames;
}


// Get the number of frames for a position or velocity file
int force_frames(char *file)
{
    int numlines, frames, blocksize;
    char line[BUFF];
    char temp[BUFF];
    
    // Use wc to get number of lines in file
    sprintf(temp, "tmp_%d", getpid());
    sprintf(command, "awk 'NF == 2' %s | wc -l > %s", file, temp);
    system(command);
    
    tmpstream = fopen(temp, "r");
    fgets(line, sizeof(line), tmpstream);
    sscanf(line, "%d", &frames);
    fclose(tmpstream);
    
    sprintf(command, "rm %s", temp);
    system(command);
    
    return frames;
}


// Reads one frame of a position file
void read_pos_file()
{
    int n;
    char line[BUFF];
    
    // Ignore first line. Second line is tilt.
    fgets(line, sizeof(line), posstream);
    fgets(line, sizeof(line), posstream);
    sscanf(line, "%lf", &tilt);
    
    strain = tilt / L;
    
    // Read and correct positions
    for (n = 0; n < NUMPART; n++)
    {
        fgets(line, sizeof(line), posstream);
        sscanf(line, "%d %lf %lf", &type[n], &x[n], &y[n]);
        LEBC(&x[n], &y[n]);
        
        if(type[n] == 1)
        {
            r[n] = 0.5;
        }
        else
        {
            r[n] = 0.7;
        }
    }
    
    assign_to_cells();
}


// Reads one frame of a position file for pebble game analysis
void read_pg_pos_file()
{
    int n;
    char line[BUFF];
    
    // Ignore first line. Second line is tilt.
    fgets(line, sizeof(line), posstream);
    fgets(line, sizeof(line), posstream);
    sscanf(line, "%lf", &tilt);
    
    strain = tilt / L;
    
    // Read and correct positions
    for (n = 0; n < NUMPART; n++)
    {
        fgets(line, sizeof(line), posstream);

        sscanf(line, "%d %lf %lf %d", &type[n], &x[n], &y[n], &rigid[n]);
                
        LEBC(&x[n], &y[n]);
        
        if(type[n] == 1)
        {
            r[n] = 0.5;
        }
        else
        {
            r[n] = 0.7;
        }
    }
    
    assign_to_cells();
}



// Reads one frame of a velocity file
void read_vel_file()
{
    int n;
    char line[BUFF];
    
    // Ignore first line. Second line is tilt.
    fgets(line, sizeof(line), velstream);
    fgets(line, sizeof(line), velstream);
    sscanf(line, "%lf", &tilt);
    
    // Read velocities
    for (n = 0; n < NUMPART; n++)
    {
        fgets(line, sizeof(line), velstream);
        sscanf(line, "%lf %lf %lf", &vx[n], &vy[n], &wz[n]);
    }
}

// Reads one frame of a stress file
void read_stress_file()
{
    int n;
    char line[BUFF];
    
    // Ignore first line. Second line is tilt.
    fgets(line, sizeof(line), stressstream);
    fgets(line, sizeof(line), stressstream);
    sscanf(line, "%lf", &tilt);
    
    // Read stresses
    for (n = 0; n < NUMPART; n++)
    {
        fgets(line, sizeof(line), stressstream);
        sscanf(line, "%lf", &sxy[n]);
    }
}


// Reads one frame of a force file
void read_force_file()
{
    int i;
    int j;
    int n;
    int type1;
    int type2;
    char line[BUFF];
    double force_magnitude;
    
    // Reset
    for (i = 0; i < NUMPART; i++)
    {
        numcon[i] = 0;
    }
        
    // First line has number of contacts
    fgets(line, sizeof(line), forcestream);
    sscanf(line, "%lf %d", &ignore, &totcon);
    
    // Read forces
    for (n = 0; n < totcon; n++)
    {
        fgets(line, sizeof(line), forcestream);
        sscanf(line, "%d %d %d %d %d %lf %lf %lf %lf", &conn, &i, &j, &type1, &type2, &fnx, &fny, &ftx, &fty);
        
        force_magnitude = mag(fnx + ftx, fny + fty);
        
        i--;
        j--;
        
        type[i] = type1;
        whichcon[i][numcon[i]] = j;
        fconn[i][numcon[i]][0] = fnx;
        fconn[i][numcon[i]][1] = fny;
        fconn[i][numcon[i]][2] = ftx;
        fconn[i][numcon[i]][3] = fty;
        fconnmag[i][numcon[i]] = force_magnitude;
        
        type[j] = type2;
        whichcon[j][numcon[j]] = i;
        fconn[j][numcon[j]][0] = -fnx;
        fconn[j][numcon[j]][1] = -fny;
        fconn[j][numcon[j]][2] = -ftx;
        fconn[j][numcon[j]][3] = -fty;
        fconnmag[j][numcon[j]] = force_magnitude;
        
        numcon[i]++;
        numcon[j]++;
        
        fmags[conn-1] = mag(fnx + ftx, fny + fty); // Store the force magnitudes
        fnmags[conn-1] = mag(fnx, fny);
        ftmags[conn-1] = mag(ftx, fty);
        fdisks[conn-1][0] = i;
        fdisks[conn-1][1] = j;
    }
}

// Reads an entire log file and stores the stresses and strains
void read_log_file(char *logfile)
{
    char fileline[BUFF];
    int ignore_int;
    double ignore_dbl;
    FILE * instream;
    
    instream = fopen(logfile, "r");
    
    numlogsteps = 0;
    
    while (fgets(fileline, sizeof(fileline), instream) != NULL)
    {
        sscanf(fileline, "%d %lf %lf %lg %lg %lg %lg %lf %lf %lg %lg %lg", &ignore_int, &strain, &ignore_dbl, &ignore_dbl, &ignore_dbl, &ignore_dbl, &ignore_dbl, &ignore_dbl, &ignore_dbl, &ignore_dbl, &stress, &ignore_dbl);
        
        stress_strain[numlogsteps][0] = strain;
        stress_strain[numlogsteps][1] = -stress;
        numlogsteps++;
    }
        
    fclose(instream);
}

void get_neighbor_cells(int p)
{
    int nx;
    int ny;
    int this_cell;
 
    nx = (int) ( (x[p] + 0.5 * L) * invdl );
    ny = (int) ( (y[p] + 0.5 * L) * invdl );
    this_cell = nx + NSIDE * ny;
    
    cells_to_check[0] = this_cell;
    

    if (nx == 0 && ( (ny > 0) && (ny < NSIDE - 1) ) ) // Left side of box but not corner
    {
        cells_to_check[1] = this_cell - 1 + NSIDE; // To the left
        cells_to_check[2] = this_cell + 1; // To the right
        cells_to_check[3] = this_cell + NSIDE; // Above
        cells_to_check[4] = this_cell + 2 * NSIDE - 1; // Above and to the left
        cells_to_check[5] = this_cell + NSIDE + 1; // Above and to the right
        cells_to_check[6] = this_cell - NSIDE; // Below
        cells_to_check[7] = this_cell - 1; // Below to the left
        cells_to_check[8] = this_cell - NSIDE + 1; // Below to the right
    }
    else if (nx == (NSIDE - 1) && ( (ny > 0) && (ny < NSIDE - 1) ) ) // Right side of box but not corner
    {
        cells_to_check[1] = this_cell - 1; // To the left
        cells_to_check[2] = this_cell - NSIDE + 1; // To the right
        cells_to_check[3] = this_cell + NSIDE; // Above
        cells_to_check[4] = this_cell + NSIDE - 1; // Above and to the left
        cells_to_check[5] = this_cell + 1; // Above and to the right
        cells_to_check[6] = this_cell - NSIDE; // Below
        cells_to_check[7] = this_cell - 1; // Below to the left
        cells_to_check[8] = this_cell - 2 * NSIDE + 1; // Below to the right
    }
    else if ( (nx > 0) && (nx < NSIDE - 1) && (ny == NSIDE - 1) ) // Top of box but not corner
    {
        cells_to_check[1] = this_cell - 1; // To the left
        cells_to_check[2] = this_cell + 1; // To the right
        cells_to_check[3] = this_cell - NSIDE * (NSIDE - 1); // Above
        cells_to_check[4] = this_cell - NSIDE * (NSIDE - 1) - 1; // Above and to the left
        cells_to_check[5] = this_cell - NSIDE * (NSIDE - 1) + 1; // Above and to the right
        cells_to_check[6] = this_cell - NSIDE; // Below
        cells_to_check[7] = this_cell - NSIDE - 1; // Below to the left
        cells_to_check[8] = this_cell - NSIDE + 1; // Below to the right
    }
    else if ( (nx > 0) && (nx < NSIDE - 1) && (ny == 0) ) // Bottom of box but not corner
    {
        cells_to_check[1] = this_cell - 1; // To the left
        cells_to_check[2] = this_cell + 1; // To the right
        cells_to_check[3] = this_cell + NSIDE; // Above
        cells_to_check[4] = this_cell + NSIDE - 1; // Above and to the left
        cells_to_check[5] = this_cell + NSIDE + 1; // Above and to the right
        cells_to_check[6] = this_cell + NSIDE * (NSIDE - 1); // Below
        cells_to_check[7] = this_cell + NSIDE * (NSIDE - 1) - 1; // Below to the left
        cells_to_check[8] = this_cell + NSIDE * (NSIDE - 1) + 1; // Below to the right
    }
    else if ( (nx == 0) && (ny == 0) ) // Bottom left corner
    {
        cells_to_check[1] = this_cell + NSIDE - 1; // To the left
        cells_to_check[2] = this_cell + 1; // To the right
        cells_to_check[3] = this_cell + NSIDE; // Above
        cells_to_check[4] = this_cell + 2 * NSIDE - 1; // Above and to the left
        cells_to_check[5] = this_cell + NSIDE + 1; // Above and to the right
        cells_to_check[6] = this_cell + NSIDE * (NSIDE - 1); // Below
        cells_to_check[7] = this_cell + NSIDE * NSIDE - 1; // Below to the left
        cells_to_check[8] = this_cell + NSIDE * (NSIDE - 1) + 1; // Below to the right
    }
    else if ( (nx == NSIDE - 1) && (ny == 0) ) // Bottom right corner
    {
        cells_to_check[1] = this_cell - 1; // To the left
        cells_to_check[2] = this_cell - NSIDE + 1; // To the right
        cells_to_check[3] = this_cell + NSIDE; // Above
        cells_to_check[4] = this_cell + NSIDE - 1; // Above and to the left
        cells_to_check[5] = this_cell + 1; // Above and to the right
        cells_to_check[6] = this_cell + NSIDE * (NSIDE - 1); // Below
        cells_to_check[7] = this_cell + NSIDE * (NSIDE - 1) - 1; // Below to the left
        cells_to_check[8] = this_cell + NSIDE * (NSIDE - 2) + 1; // Below to the right
    }
    else if ( (nx == 0) && (ny == NSIDE - 1) ) // Upper left corner
    {
        cells_to_check[1] = this_cell + NSIDE - 1; // To the left
        cells_to_check[2] = this_cell + 1; // To the right
        cells_to_check[3] = this_cell - NSIDE * (NSIDE - 1); // Above
        cells_to_check[4] = this_cell - NSIDE * (NSIDE - 2) - 1; // Above to the left
        cells_to_check[5] = this_cell - NSIDE * (NSIDE - 1) + 1; // Above to the right
        cells_to_check[6] = this_cell - NSIDE; // Below
        cells_to_check[7] = this_cell - 1; // Below and to the left
        cells_to_check[8] = this_cell - NSIDE + 1; // Below to the right
    }
    else if ( (nx == NSIDE - 1) && (ny == NSIDE - 1) ) // Upper right corner
    {
        cells_to_check[1] = this_cell - 1; // To the left
        cells_to_check[2] = this_cell - NSIDE + 1; // To the right
        cells_to_check[3] = this_cell - NSIDE * (NSIDE - 1); // Above
        cells_to_check[4] = this_cell - NSIDE * (NSIDE - 1) - 1; // Above to the left
        cells_to_check[5] = this_cell - NSIDE * NSIDE + 1; // Above to the right
        cells_to_check[6] = this_cell - NSIDE; // Below
        cells_to_check[7] = this_cell - NSIDE - 1; // Below and to the left
        cells_to_check[8] = this_cell - 2 * NSIDE + 1; // Below to the right
    }
    else // Bulk
    {
        cells_to_check[1] = this_cell - 1; // To the left
        cells_to_check[2] = this_cell + 1; // To the right
        cells_to_check[3] = this_cell + NSIDE; // Above
        cells_to_check[4] = this_cell + NSIDE - 1; // Above to the left
        cells_to_check[5] = this_cell + NSIDE + 1; // Above to the right
        cells_to_check[6] = this_cell - NSIDE; // Below
        cells_to_check[7] = this_cell - NSIDE - 1; // Below and to the left
        cells_to_check[8] = this_cell - NSIDE + 1; // Below to the right
    }
}


void get_neighbors(int p)
{
    int i;
    int n;
    int cell;
    int q;
    
    get_neighbor_cells(p);
    
    numneighbors = 0;
    
    for (n = 0; n < 9; n++)
    {
        cell = cells_to_check[n];
        
        for (i = 0; i < cellpop[cell]; i++)
        {
            q = celldisks[cell][i];
            
            if(p != q)
            {
                neighbors[numneighbors] = q;
                numneighbors++;
            }
        }
    }
}


void get_stress()
{
    // We currently have a value for the strain and want to get the stress
    
    // The log files occasionally have a different number of lines as the pos/force files; therefore we have to find the closest strain in the log file to the current strain in the pos/force files and then use the corresponding stress value
    
    int checking = 1;
    int n = 0;
    double tol;
    
    tol = 0.5 * (stress_strain[1][0] - stress_strain[0][0]); // Half the log file strain step
    
    while (checking && (n < numlogsteps))
    {
        if( fabs(stress_strain[n][0] - strain) < tol )
        {
            stress = stress_strain[n][1];
            checking = 0;
        }
        
        n++;
    }
}

// Compute shear stress and update total stress on two touching disks
void compute_stress(double a1, double a2, double aij, double ahatx, double fy, double *sxy_1, double *sxy_2, double invL)
{
    double s1, s2; // Stresses from interaction
    
    s1 = (a1 * ahatx * fy) *  invL * invL;
    s2 = (a2 * ahatx * fy) *  invL * invL;
    
    *sxy_1 += s1;
    *sxy_2 += s2;
}

