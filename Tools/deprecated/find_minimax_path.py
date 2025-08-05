import logging
from typing import List, Tuple

import numpy as np
from attrs import define, field
from numpy.typing import NDArray

from Tools.analysis_tools import create_or_load_logger


@define
class MinimalMaxDistancePath:
    matrix: NDArray[np.float64]

    base_log_level: int = field(default=40)
    shell_log_level: int = field(default=40)

    base_logger: logging.Logger = field(init=False)
    shell_logger: logging.Logger = field(init=False)

    def __attrs_post_init__(self) -> None:

        self.base_logger = create_or_load_logger(
            name="BaseLogger", log_level=self.base_log_level
        )
        self.shell_logger = create_or_load_logger(
            name="ShellLogger", log_level=self.shell_log_level
        )

    def _prim_mst(self) -> List[Tuple[int, int, float]]:
        """
        Generate a Minimum Spanning Tree (MST) using Prim's algorithm and calculate
        the maximum edge weight in the MST.

        Returns:
            List[Tuple[int, int, float]]: List of edges in the MST along with their weights.
        """
        num_vertices = self.matrix.shape[0]
        selected = np.zeros(num_vertices, dtype=bool)
        edges = []

        # Start with the first vertex.
        selected[0] = True

        for _ in range(num_vertices - 1):
            min_distance = np.inf
            x = 0
            y = 0
            for i in range(num_vertices):
                if selected[i]:
                    for j in range(num_vertices):
                        if not selected[j] and self.matrix[i][j] < min_distance:
                            min_distance = self.matrix[i][j]
                            x = i
                            y = j
            edges.append((x, y, min_distance))
            selected[y] = True

        return edges

    def find_max_edge_weight_in_mst(self) -> float:
        """
        Find the maximum edge weight in the MST.

        Returns:
            float: The maximum edge weight in the MST.
        """
        mst_edges = self._prim_mst()
        self.base_logger.info("MST Edges: %s", mst_edges)

        # Find the maximum edge weight in the MST.
        max_edge_weight = max(edge[2] for edge in mst_edges)
        self.base_logger.info("Maximum Edge Weight in MST: %s", max_edge_weight)

        return max_edge_weight
