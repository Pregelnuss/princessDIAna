import pandas as pd
import numpy as np
from collections import defaultdict
import sys

class NoisyORFactorGraph:
    def __init__(self, leak_prob=0.001, inhibition_prob=0.1, sparse_prior=0.01):
        self.leak_prob = leak_prob
        self.inhibition_prob = inhibition_prob
        self.sparse_prior = sparse_prior  # AMR proteins are rare
        
        self.proteins = set()
        self.peptides = set()
        self.peptide_to_proteins = defaultdict(set)
        self.protein_to_peptides = defaultdict(set)
        self.peptide_evidence = {}  # peptide -> probability of true observation
        
        # Messages for Belief Propagation
        self.msg_protein_to_peptide = defaultdict(dict)
        self.msg_peptide_to_protein = defaultdict(dict)
        self.protein_beliefs = {}

    def add_edge(self, peptide, protein, pep):
        self.proteins.add(protein)
        self.peptides.add(peptide)
        self.peptide_to_proteins[peptide].add(protein)
        self.protein_to_peptides[protein].add(peptide)
        self.peptide_evidence[peptide] = 1.0 - pep  # Probability peptide is real

    def initialize_messages(self):
        for protein in self.proteins:
            self.protein_beliefs[protein] = self.sparse_prior
            for peptide in self.protein_to_peptides[protein]:
                self.msg_protein_to_peptide[protein][peptide] = self.sparse_prior
                self.msg_peptide_to_protein[peptide][protein] = 1.0  # Neutral initial message

    def run_loopy_belief_propagation(self, max_iterations=100, tolerance=1e-4, log_file=None):
        def log(msg):
            if log_file: log_file.write(msg + "\n"); log_file.flush()
            
        self.initialize_messages()
        convergence_history = []

        for iteration in range(max_iterations):
            max_change = 0.0
            
            # 1. Update messages from peptides to proteins
            for peptide in self.peptides:
                parents = self.peptide_to_proteins[peptide]
                obs = self.peptide_evidence[peptide]
                
                for protein in parents:
                    # Probability peptide is explained by OTHER proteins
                    prob_explained_by_others = 1.0 - self.leak_prob
                    for other_p in parents:
                        if other_p == protein: continue
                        msg = self.msg_protein_to_peptide[other_p][peptide]
                        prob_explained_by_others *= (1.0 - (1.0 - self.inhibition_prob) * msg)
                    
                    prob_peptide_given_others = 1.0 - prob_explained_by_others
                    
                    # Likelihood ratio: P(obs | protein present) / P(obs | protein absent)
                    p_given_present = (1.0 - self.inhibition_prob) * obs + self.leak_prob * (1 - obs)
                    p_given_absent = prob_peptide_given_others * obs + self.leak_prob * (1 - obs)
                    
                    # Avoid division by zero
                    p_given_absent = max(p_given_absent, 1e-10)
                    likelihood_ratio = p_given_present / p_given_absent
                    
                    # New message is prior * likelihood ratio, normalized
                    new_msg = (self.sparse_prior * likelihood_ratio) / \
                              (self.sparse_prior * likelihood_ratio + (1 - self.sparse_prior))
                    
                    old_msg = self.msg_peptide_to_protein[peptide][protein]
                    max_change = max(max_change, abs(new_msg - old_msg))
                    self.msg_peptide_to_protein[peptide][protein] = new_msg

            # 2. Update messages from proteins to peptides (and beliefs)
            for protein in self.proteins:
                children = self.protein_to_peptides[protein]
                if not children:
                    self.protein_beliefs[protein] = self.sparse_prior
                    continue
                
                # Belief is proportional to prior * product of incoming messages
                log_odds = np.log(self.sparse_prior / (1 - self.sparse_prior))
                for peptide in children:
                    msg = self.msg_peptide_to_protein[peptide][protein]
                    log_odds += np.log(max(msg, 1e-10) / max(1 - msg, 1e-10))
                
                new_belief = 1.0 / (1.0 + np.exp(-log_odds))
                max_change = max(max_change, abs(new_belief - self.protein_beliefs[protein]))
                self.protein_beliefs[protein] = new_belief
                
                # Update outgoing messages to be the new belief
                for peptide in children:
                    self.msg_protein_to_peptide[protein][peptide] = new_belief

            convergence_history.append({'iteration': iteration + 1, 'max_change': max_change})
            if log_file and iteration % 10 == 0:
                log(f"Iter {iteration+1}: max_change={max_change:.6f}")
                
            if max_change < tolerance:
                if log_file: log(f"Converged at iteration {iteration + 1}")
                break

        return convergence_history

    def get_results(self):
        return pd.DataFrame([
            {'Protein_ID': p, 'Posterior_Probability': self.protein_beliefs[p], 
             'Num_Peptides': len(self.protein_to_peptides[p])}
            for p in self.proteins
        ])

def run_noisy_or_inference(edges_path, output_path, convergence_path, sample_id, 
                           max_iterations, tolerance, leak_prob, inhibition_prob, log_path):
    """
    Main function to run Noisy-OR inference on bipartite graph edges.
    """
    with open(log_path, 'w') as log:
        try:
            log.write(f"Starting Noisy-OR inference for sample: {sample_id}\n")
            log.write(f"Input edges: {edges_path}\n")
            log.write(f"Parameters: max_iter={max_iterations}, tol={tolerance}, leak={leak_prob}, inhibit={inhibition_prob}\n")
            
            # 1. Load bipartite graph edges
            log.write("Loading bipartite graph edges...\n")
            edges_df = pd.read_parquet(edges_path)
            log.write(f"Loaded {len(edges_df)} edges\n")
            
            if edges_df.empty:
                log.write("WARNING: Empty edge list. Creating empty output.\n")
                empty_df = pd.DataFrame(columns=['Protein_ID', 'Posterior_Probability', 'Num_Peptides'])
                empty_df.to_parquet(output_path, index=False)
                pd.DataFrame(columns=['iteration', 'max_change', 'mean_protein_belief']).to_csv(convergence_path, sep='\t', index=False)
                return
            
            # 2. Build factor graph
            log.write("Building Noisy-OR factor graph...\n")
            graph = NoisyORFactorGraph(leak_prob=leak_prob, inhibition_prob=inhibition_prob)
            
            for _, row in edges_df.iterrows():
                graph.add_edge(
                    peptide=row['Peptide'],
                    protein=row['Protein_ID'],
                    pep=row['PEP']
                )
                
            log.write(f"Graph built: {len(graph.proteins)} proteins, {len(graph.peptides)} peptides\n")
            
            # 3. Run inference
            log.write("Running Loopy Belief Propagation...\n")
            convergence_history = graph.run_loopy_belief_propagation(
                max_iterations=max_iterations,
                tolerance=tolerance,
                log_file=log
            )
            
            # 4. Get results
            log.write("Extracting posterior probabilities...\n")
            results_df = graph.get_results()
            results_df['Sample_ID'] = sample_id
            
            # Sort by posterior probability (descending)
            results_df = results_df.sort_values('Posterior_Probability', ascending=False)
            
            # 5. Save results
            results_df.to_parquet(output_path, index=False)
            log.write(f"Posterior probabilities saved to: {output_path}\n")
            
            # 6. Save convergence history
            convergence_df = pd.DataFrame(convergence_history)
            convergence_df.to_csv(convergence_path, sep='\t', index=False)
            log.write(f"Convergence history saved to: {convergence_path}\n")
            
            # 7. Log summary
            log.write(f"\n=== Noisy-OR Inference Summary ===\n")
            log.write(f"Total proteins: {len(results_df)}\n")
            log.write(f"Proteins with P > 0.5: {len(results_df[results_df['Posterior_Probability'] > 0.5])}\n")
            log.write(f"Proteins with P > 0.9: {len(results_df[results_df['Posterior_Probability'] > 0.9])}\n")
            log.write(f"Mean posterior: {results_df['Posterior_Probability'].mean():.4f}\n")
            log.write(f"Median posterior: {results_df['Posterior_Probability'].median():.4f}\n")
            log.write("Noisy-OR inference completed successfully.\n")
            
        except Exception as e:
            error_msg = f"ERROR: Noisy-OR inference failed. {str(e)}\n"
            log.write(error_msg)
            import traceback
            log.write(traceback.format_exc())
            print(error_msg, file=sys.stderr)
            sys.exit(1)


# Snakemake integration
if __name__ == "__main__":
    run_noisy_or_inference(
        edges_path=snakemake.input.edges,
        output_path=snakemake.output.posteriors,
        convergence_path=snakemake.output.convergence,
        sample_id=snakemake.wildcards.sample,
        max_iterations=snakemake.params.max_iterations,
        tolerance=snakemake.params.tolerance,
        leak_prob=snakemake.params.leak_probability,
        inhibition_prob=snakemake.params.inhibition_probability,
        log_path=snakemake.log[0]
    )