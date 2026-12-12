
// This version of the cluster code should be used on position files that indicate whether particles are rigid. It can find purely rigid networks or rigid networks with additional properties, such as those where each particle has at least 3 contacts.

#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdbool.h>
#include "params.h"
#include "protos.h"
#include "common.h"
#include "definitions.h"

#define MAXNETS NUMPART
#define MAXLABELS NUMPART
#define MINCONS 3
#define PRINT_POS 0
#define MAXFRAME 10000

// Select the type of contact network
#define CONTACT 0
#define SFN_PEAK_FORCE 0
#define RIGID_NET 1

//#define SFN_FFRAC 0

// Force threshold used to build networks
//#define FTHRESH 0.1
//#define FRICFTHRESH 0.001


// Function declarations
void get_clusters();
void check_percolation_strip();
void get_cluster_sizes();
//void make_vlist();
void update_innet();

// Globals
int INTERVAL = 1; // How many times you read the force file for every time you read the position file
FILE *newposstream;
FILE *csizesstream;
FILE *nonpercsizesstream;
FILE *percclusterfracstream;
FILE *percclusteraffilstream;
FILE *fracrigidstream;
FILE *percfracrigidstream;
FILE *nonpercfracrigidstream;
int cluster[NUMPART];
int clusterLabel[NUMPART+1];
int in_network[NUMPART];
int perc_statuses[MAXNETS][2];
int perc_status;
int testnet;
int subnetwork[NUMPART];
int x_perc, y_perc, percolates;
double favg, v_top;
double FORCE_FRAC, FORCE_THRESH;
double s1, s2;
double start_strain, end_strain;
int SNAPSHOTS = 5;
int TRANS_FRAMES;
int num_clustered_disks;
double K = 0.0, PEAK_FORCE = 0., FRICFTHRESH = 0.01;
double FORCE_FRAC, FORCE_THRESH;
double Z;


int main(int argc, char *argv[])
{
    // Inputs
    sscanf(argv[1], "%lf", &rate);
    sscanf(argv[2], "%lf", &minstrain);
    sscanf(argv[3], "%d", &ic);
    sscanf(argv[4], "%s", posfile);
    sscanf(argv[5], "%s", forcefile);
    sscanf(argv[6], "%s", logfile);
    sscanf(argv[7], "%lf", &start_strain);
    sscanf(argv[8], "%lf", &end_strain);
    sscanf(argv[9], "%lf", &K);
    sscanf(argv[10], "%lf", &PEAK_FORCE);
    
        
    // Local variables
    int i, frame, p1, p2, n, numsteps, snapshot;
    char outfile1[BBUFF], outfile2[BBUFF], newposfile[BBBUFF], csizesfile[BBUFF], nonpercsizesfile[BBUFF], percclusterfracfile[BBUFF], percclusteraffilfile[BBUFF];
    char fracrigidfile[BBUFF];
    char percfracrigidfile[BBUFF];
    char nonpercfracrigidfile[BBUFF];
    char basedir[64];
    double dstrain, next_strain;
    FILE *outstream1, *outstream2;
    
    sprintf(basedir, "cluster_analysis");

        
    // Directory and files for output
    if(CONTACT)
    {
        sprintf(outdir, "%s/SR%.0e/ic%03d/MINCON_%d/contact", basedir, rate, ic, MINCONS);
        sprintf(command, "mkdir -p %s", outdir);
        system(command);
        sprintf(outfile1, "%s/perc_status_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(csizesfile, "%s/CSD_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(nonpercsizesfile, "%s/CSDnonperc_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(percclusterfracfile, "%s/percclusterfrac_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(percclusteraffilfile, "%s/percclusteraffil_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(fracrigidfile, "%s/LCfracrigid_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(percfracrigidfile, "%s/percfracrigid_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(nonpercfracrigidfile, "%s/nonpercfracrigid_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(newposfile, "%s_MINCONS%d_nets", posfile, MINCONS);
        
    }
    else if(SFN_PEAK_FORCE)
    {
        sprintf(outdir, "%s/SR%.0e/ic%03d/MINCON_%d/peak_force/K%.3lf", basedir, rate, ic, MINCONS, K);
        sprintf(command, "mkdir -p %s", outdir);
        system(command);
        sprintf(outfile1, "%s/perc_status_SR%.0e_ic%03d_K%.3lf_s%08.4lf-%08.4lf", outdir, rate, ic, K, start_strain, end_strain);
        sprintf(csizesfile, "%s/CSD_SR%.0e_ic%03d_K%.3lf_s%08.4lf-%08.4lf", outdir, rate, ic, K, start_strain, end_strain);
        sprintf(nonpercsizesfile, "%s/CSDnonperc_SR%.0e_ic%03d_K%.3lf_s%08.4lf-%08.4lf", outdir, rate, ic, K, start_strain, end_strain);
        sprintf(percclusterfracfile, "%s/percclusterfrac_SR%.0e_ic%03d_K%.3lf_s%08.4lf-%08.4lf", outdir, rate, ic, K, start_strain, end_strain);
        sprintf(percclusteraffilfile, "%s/percclusteraffil_SR%.0e_ic%03d_K%.3lf_s%08.4lf-%08.4lf", outdir, rate, ic, K, start_strain, end_strain);
        sprintf(fracrigidfile, "%s/LCfracrigid_SR%.0e_ic%03d_K%.3lf_s%08.4lf-%08.4lf", outdir, rate, ic, K, start_strain, end_strain);
        sprintf(percfracrigidfile, "%s/percfracrigid_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(nonpercfracrigidfile, "%s/nonpercfracrigid_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(newposfile, "%s_MINCONS%d_PEAK_FORCE_nets", posfile, MINCONS);
    }
    else if(RIGID_NET)
    {
        sprintf(outdir, "%s/SR%.0e/ic%03d/rigid", basedir, rate, ic);
        sprintf(command, "mkdir -p %s", outdir);
        system(command);
        sprintf(outfile1, "%s/perc_status_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(csizesfile, "%s/CSD_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(nonpercsizesfile, "%s/CSDnonperc_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(percclusterfracfile, "%s/percclusterfrac_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(percclusteraffilfile, "%s/percclusteraffil_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(fracrigidfile, "%s/LCfracrigid_SR%.0e_ic%03d_s%08.4lf-%08.4lf", outdir, rate, ic, start_strain, end_strain);
        sprintf(newposfile, "%s_rigid_nets", posfile);
    }



    
    // Sets cell grid and does dynamic memory allocation
    initialize();
    
    
    // Open files
    posstream = fopen(posfile, "r");
    forcestream = fopen(forcefile, "r");
    outstream1 = fopen(outfile1, "w");
    csizesstream = fopen(csizesfile, "w");
    nonpercsizesstream = fopen(nonpercsizesfile, "w");
    percclusterfracstream = fopen(percclusterfracfile, "w");
    percclusteraffilstream = fopen(percclusteraffilfile, "w");
    fracrigidstream = fopen(fracrigidfile, "w");
    if (!RIGID_NET)
    {
        percfracrigidstream = fopen(percfracrigidfile, "w");
        nonpercfracrigidstream = fopen(nonpercfracrigidfile, "w");
    }
    
#if (PRINT_POS)
    newposstream = fopen(newposfile, "w");
#endif
    
    // Read log file first so we know stresses and strains
    read_log_file(logfile);
    
    // Now read position and force data calculating the percolation at each frame
    numframes = pv_frames(posfile);

    if(numframes > MAXFRAME)
        numframes = MAXFRAME;
    
    fprintf(stderr, "numframes to analyze = %d\n", numframes);
    
    strain = 0.;
    next_strain = s1;
    snapshot = 0;
    
    for (frame = 0; frame < numframes; frame++)
    {
        // Update positions & net affiliations
        read_pg_pos_file();
        
        // Force files haven't been filtered so may need to read past some data
        for (int force_frame = 0; force_frame < INTERVAL; force_frame++)
            read_force_file();

        
        if( strain > minstrain )
        {
            get_stress();
	    
            update_innet();
            
            get_clusters();

            check_percolation_strip();
            
            get_cluster_sizes();
            
            fprintf(stderr, "frame = %d, strain = %lf, stress = %g\n", frame, strain, stress);
            
            fprintf(outstream1, "%lf %d %d %g\n", strain, percolates, num_clustered_disks, stress);

        }
    }
    
    // Close files
    fclose(posstream);
    fclose(outstream1);
    fclose(csizesstream);
    fclose(nonpercsizesstream);
    fclose(percclusterfracstream);
    fclose(percclusteraffilstream);
    fclose(fracrigidstream);
    if (!RIGID_NET)
    {
        fclose(percfracrigidstream);
        fclose(nonpercfracrigidstream);
    }

    
#if (PRINT_POS)
    fclose(newposstream);
#endif
    
    return 0;
}

// Determines whether a network of particles percoaltes accross the x or y direction
void get_clusters()
{
    int i, j, p1, p2, clusterNumber = 1, oldCluster, newCluster;
    
    // Reset
    clusterLabel[0] = 0;
    
    for (i = 0; i < NUMPART; i++)
    {
        cluster[i] = 0; // 0 is the "non-cluster"; stuff with label zero isn't in a cluster 
        clusterLabel[i+1] = i+1; // Always want to keep the label for the zero cluster 0
    }
    
    for (p1 = 0; p1 < NUMPART; p1++)
    {
        if (in_network[p1])
        {
            if (cluster[p1] == 0)
            {
                cluster[p1] = clusterNumber;
                clusterNumber++;
            }
            
            // Loop over all neighbors
            for (i = 0; i < numcon[p1]; i++)
            {
                p2 = whichcon[p1][i];
 
                if (in_network[p2])
                {
                    if (cluster[p2] == 0) // If neighbor isn't labeled, give same label
                    {
                        cluster[p2] = cluster[p1];
                    }
                    else if(cluster[p2] > 0) // If already labeld, merge + assign all the lowest label
                    {
                        // Find the lower label
                        if (clusterLabel[cluster[p2]] < clusterLabel[cluster[p1]] )
                        {
                            oldCluster = clusterLabel[cluster[p1]];
                            newCluster = clusterLabel[cluster[p2]];
                        }
                        else
                        {
                            newCluster = clusterLabel[cluster[p1]];
                            oldCluster = clusterLabel[cluster[p2]];
                        }
                        
                        // Merge
                        for (j = 0; j < NUMPART; j++)
                        {
                            if (clusterLabel[j] == oldCluster)
                            {
                                clusterLabel[j] = newCluster;
                            }
                        }
                    }
                }
            }
                
            
        }
        
    }

#if (PRINT_POS)
    // Print to new postition file with particles now labeled with their network affiliations
    fprintf(newposstream, "%lf\n", L);
    fprintf(newposstream, "%lf\n", tilt);

    for (i = 0; i < NUMPART; i++)
    {
        fprintf(newposstream, "%d %lf %lf %d %d\n", type[i], x[i], y[i],  clusterLabel[cluster[i]], numcon[i]);
    }
#endif
    
}


void check_percolation_strip()
{
    int i, j, p, q, keepGoing, found_disk, net;
    double ds = 1.4, strip;
    
    // Set to false by default
    percolates = 0;
    
    for (i = 0; i < MAXNETS; i++)
        for (j = 0; j < 2; j++)
            perc_statuses[i][j] = 0;
    
    // Check x-perc
    net = 0;
    
    while( net < (MAXNETS-1) )
    {
        net++;
        strip = -0.5 * L + 0.5 * ds;
        keepGoing = 1;
        
        while ((strip < (0.5 * L)) && (keepGoing))
        {
            found_disk = 0;
            p = 0;
            
            // Search system for disk that is in the strip and in the network
            while ( (p < NUMPART) && (!found_disk) )
            {
                if ( (clusterLabel[cluster[p]] == net) && (fabs(x[p] - strip) < 0.5 * ds) ) found_disk = 1;
                p++;
            }
            
            // If no disk in the network was found in this strip then the network doesn't percolate
            if(!found_disk) keepGoing = 0;
            strip += ds;
        }
        
        if(keepGoing) perc_statuses[net][0] = 1;
    }
    
    // Check y-perc
    net = 0;
    
    while( net < (MAXNETS-1) )
    {
        net++;
        strip = -0.5 * L + 0.5 * ds;
        keepGoing = 1;
        
        while ((strip < (0.5 * L)) && (keepGoing))
        {
            found_disk = 0;
            p = 0;
            
            // Search system for disk that is in the strip and in the network
            while ( (p < NUMPART) && (!found_disk) )
            {
                if ( (clusterLabel[cluster[p]] == net) && (fabs(y[p] - strip) < 0.5 * ds) ) found_disk = 1;
                p++;
            }
            
            // If no disk in the network was found in this strip then the network doesn't percolate
            if(!found_disk) keepGoing = 0;
            strip += ds;
        }
        
        if(keepGoing) perc_statuses[net][1] = 1;
    }
    
    for (i = 0; i < MAXNETS; i++)
        if (perc_statuses[i][0] * perc_statuses[i][1] == 1) percolates = 1;
    
}


void get_cluster_sizes()
{
    int i, label, p, largest_cluster = 0, max_size = 0;
    int n_cluster, n_perc_cluster;
    int csizes[NUMPART]; // Index is the label-1, stored value is number of disks in the cluster with that label
    int csizes_np[NUMPART]; // Non-percolating cluster sizes
    int size_dist[NUMPART]; // Index is size-1
    int size_dist_np[NUMPART]; // Non-percolating size dist
    int LC_label, perc_label;
    int LC_size, LC_rigid_size;
    int numrigid;
    int net;
    double rigidfrac[NUMPART];
    
    num_clustered_disks = 0;
    
    // Reset
    for (i = 0; i < NUMPART; i++)
    {
        csizes[i] = 0;
        size_dist[i] = 0;
        csizes_np[i] = 0;
        size_dist_np[i] = 0;
        rigidfrac[i] = 0.;
    }
    
    // Get cluster sizes; don't care about disks not in a cluster (i.e. those in a cluster labeled "0")
    for (p = 0; p < NUMPART; p++)
    {
        label = clusterLabel[cluster[p]];
        
        if(label > 0)
        {
            csizes[label-1]++;
            
            if(perc_statuses[label][0] * perc_statuses[label][1] == 0) csizes_np[label-1]++;
            
            if( rigid[p] ) rigidfrac[label-1] += 1.;
        }
    }
    
    // Count the number of clusters of each size
    for (i = 0; i < NUMPART; i++)
    {
        size_dist[csizes[i]]++;
        size_dist_np[csizes_np[i]]++;
    }
    
    // Get the max size
    for (i = 0; i < NUMPART; i++)
    {
        if(csizes[i] > max_size)
        {
            max_size = csizes[i];
            LC_label = clusterLabel[cluster[i]];
        }
    }
    
    // Now record number (if > 0) of each cluster size from 1 to max
    for (i = 1; i <= max_size; i++) if(size_dist[i] > 0) fprintf(csizesstream, "%d %d\n", i, size_dist[i]);
    
    // Now record number (if > 0) of each non-percolating cluster size from 1 to max
    for (i = 1; i <= max_size; i++) if(size_dist_np[i] > 0) fprintf(nonpercsizesstream, "%d %d\n", i, size_dist_np[i]);
    
    for (p = 0; p <NUMPART; p++) if(clusterLabel[cluster[p]] > 0) num_clustered_disks++;
    
    // Now record the fraction of disks in a cluster that are in the percolating cluster
    n_cluster = 0;
    n_perc_cluster = 0;
    
    for (p = 0; p < NUMPART; p++)
    {
        if(in_network[p] > 0)
        {
            n_cluster++;
            
            label = clusterLabel[cluster[p]];
            if(perc_statuses[label][0] * perc_statuses[label][1] == 1) n_perc_cluster++;
        }
    }
    
    if(n_cluster > 0) fprintf(percclusterfracstream, "%f\n", (float) n_perc_cluster / n_cluster );
    
    
    // Record whether disks are in a percolating cluster
    for (p = 0; p < NUMPART; p++)
    {
        label = clusterLabel[cluster[p]];
        perc_status = perc_statuses[label][0] * perc_statuses[label][1];
        
        // Normal code
        fprintf(percclusteraffilstream, "%d\n", perc_status);
    }
    
    fprintf(percclusteraffilstream, "\n");
    fprintf(csizesstream, "\n");
    fprintf(nonpercsizesstream, "\n");
    
    // Get and record the fraction of particles in the largest cluster that are rigid
    LC_size = 0;
    LC_rigid_size = 0;
    numrigid = 0;
    
    
    for (p = 0; p < NUMPART; p++)
    {
        if ( clusterLabel[cluster[p]] == LC_label )
        {
            LC_size++;
            if( rigid[p] ) LC_rigid_size++;
        }
        
        if( rigid[p] ) numrigid++;
    }
    
    // Get Z
    Z = 0;
    
    for (p = 0; p < NUMPART; p++) Z += numcon[p];
    
    Z /= NUMPART;
    
    //  LC frac rigid   -----  num LC / NUMPART ------ numrigid / NUMPART ------- num LC ---------- Z
    fprintf(fracrigidstream, "%lf %lf %lf %d %lf\n", (double) LC_rigid_size / LC_size, (double) LC_size / NUMPART, (double) numrigid / NUMPART, LC_size, Z);
    
    
    
    // Record the fraction of particles that are rigid in percolating and non-percolating clusters
    if ( !RIGID_NET )
    {
        for (label = 1; label < MAXNETS; label++)
        {
            if (csizes[label-1] > 0)
            {
                perc_status = perc_statuses[label][0] * perc_statuses[label][1];
                
                rigidfrac[label-1] /= csizes[label-1];
                                                
                if ( perc_status == 0 )
                {
                    fprintf(nonpercfracrigidstream, "%.3lf %d %d\n", rigidfrac[label-1], csizes[label-1], perc_status);
                }
                else
                {
                    fprintf(percfracrigidstream, "%.3lf %d %d\n", rigidfrac[label-1], csizes[label-1], perc_status);
                }
            }
        }
    }
}


void update_innet()
{
    int i, j, k, p, q, n, c1, c2, c3;
    double fnx, fny, ftx, fty, fn, ft, f;
    double vx_naff, vmag_naff;
    double overlap;
    double rij;
    double R1pR2;
    
    for (p = 0; p < NUMPART; p++)
    {
        in_network[p] = 0;
        n = 0;
           
        //if(rigid[p])
        if (true)
        {
            if(CONTACT)
            {
                if (numcon[p] >= MINCONS) in_network[p] = 1;
            }
            else if(SFN_PEAK_FORCE)
            {
                for (i = 0; i < numcon[p]; i++)
                {
                    fnx = fconn[p][i][0];
                    fny = fconn[p][i][1];
                    ftx = fconn[p][i][2];
                    fty = fconn[p][i][3];
                    
                    fn = mag(fnx, fny);
                    ft = mag(ftx, fty);
                    f = mag(fnx + ftx, fny + fty);
                    
                    // Get overlap
                    q = whichcon[p][i];
                    R1pR2 = r[p] + r[q];
                    rij = dist(p, q);
                    overlap = R1pR2 - rij;
                                        
                    
                    if( SFN_PEAK_FORCE && (f > K * PEAK_FORCE) ) n++;
                                                    
                }
                
                if (n >= MINCONS) in_network[p] = 1;
            
            }
            else if(RIGID_NET)
            {
                if(rigid[p]) in_network[p] = 1;
            }
            
        }
    }
}
