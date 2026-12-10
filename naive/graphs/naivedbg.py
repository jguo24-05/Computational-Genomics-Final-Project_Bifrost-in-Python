# naive de bruijn graph implementation
import math

class DBG:
     
   class Node:
      def __init__(self, string):
         self.string = string
         self.prev = set()
         self.next = set()
      
   def __init__(self, k, sequence):
      if k < 2 or k > len(sequence):
            raise ValueError("Invalid k")

      self.sequence = sequence

      self.k = k

      self.kmer_index = {}
      self.nodes = {}
      self.edges = {}

      self.build_kmer_index()
      self.build_graph()

   def build_kmer_index(self):
      for i in range(len(self.sequence) - self.k + 1):
         kmer = self.sequence[i:i + self.k]

         if kmer not in self.kmer_index:
            self.kmer_index[kmer] = []

         self.kmer_index[kmer].append(i)

   def build_graph(self):
      for kmer in self.kmer_index:
        prefix = kmer[:-1]
        suffix = kmer[1:]

        if prefix not in self.nodes:
            self.nodes[prefix] = self.Node(prefix)

        if suffix not in self.nodes:
            self.nodes[suffix] = self.Node(suffix)

        source = self.nodes[prefix]
        target = self.nodes[suffix]

        source.next.add(suffix)
        target.prev.add(prefix)

        self.edges[kmer] = (prefix, suffix)

   def indegree(self, node):
    return len(self.nodes[node].prev)

   def outdegree(self, node):
      return len(self.nodes[node].next)