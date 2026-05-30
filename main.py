import copy
from dataclasses import dataclass
from enum import Enum

type MorphogenId = str

type Morphogen = int


class Ordering(Enum):
    EQ = 0
    GT = 1
    LT = 2


@dataclass
class Condition:
    morphogen: MorphogenId
    ordering: Ordering
    level: int


@dataclass
class ProduceMorphogen:
    morphogen: MorphogenId
    level: int


type Action = ProduceMorphogen


@dataclass
class Gene:
    conditions: list[Condition]
    actions: list[Action]


type Plasmid = list[Gene]


@dataclass
class Cell:
    is_alive: bool
    morphogens: dict[MorphogenId, Morphogen]


class Array[T](list[T]):
    def __getitem__(self, index: int) -> T | None:
        if index < 0 or index >= len(self):
            return None
        else:
            return super().__getitem__(index)


class Tissue(Array[Array[Cell]]):
    def __init__(self, height: int, width: int):
        row = Array(Cell(False, {}) for _ in range(width))
        array = Array(copy.deepcopy(row) for _ in range(height))
        super().__init__(array)


def get_neighbours(tissue: Tissue, row: int, column: int) -> list[Cell]:
    # depending on if the row number is even or not, we need to look at different coordinates for the columns in the rows above and below
    delta = -1 if row % 2 == 0 else 1
    coordinates = [(row - 1, column), (row - 1, column + delta),  # row above
                   (row, column - 1), (row, column + 1),  # same row
                   (row + 1, column), (row + 1, column + delta)]  # row below
    neighbours = []
    for row, column in coordinates:
        maybe = tissue[row]
        if maybe is not None:
            maybe = maybe[column]
            if maybe is not None:
                neighbours.append(maybe)
    return neighbours


def evaluate_conditions(cell: Cell, conditions: list[Condition]):
    res = True
    for condition in conditions:
        cell_level = 0
        if condition.morphogen in cell.morphogens:
            cell_level = cell.morphogens[condition.morphogen]
        match condition.ordering:
            case Ordering.LT:
                res = res and cell_level < condition.level
            case Ordering.EQ:
                res = res and cell_level == condition.level
            case Ordering.GT:
                res = res and cell_level > condition.level
    return res


def update_next_cell(next_cell: Cell, current_cell: Cell, current_neighbours: list[Cell], plasmid: Plasmid):
    # decay morphogens
    for morphogen, level in current_cell.morphogens.items():
        next_cell.morphogens[morphogen] = max(0, level - 1)
    # spread morphogens
    for neighbour in current_neighbours:
        for morphogen, level in neighbour.morphogens.items():
            if not morphogen in next_cell.morphogens or next_cell.morphogens[morphogen] < level:
                next_cell.morphogens[morphogen] = level - 1
    # execute plasmid
    if current_cell.is_alive:
        for gene in plasmid:
            if evaluate_conditions(current_cell, gene.conditions):
                for action in gene.actions:
                    if not action.morphogen in current_cell.morphogens or action.level > next_cell.morphogens[action.morphogen]:
                        next_cell.morphogens[action.morphogen] = action.level


def step(current_tissue: Tissue, next_tissue: Tissue, plasmid: Plasmid):
    for row_index, row in enumerate(current_tissue):
        for column_index, current_cell in enumerate(row):
            current_neighbours = get_neighbours(current_tissue, row_index, column_index)
            next_cell = next_tissue[row_index][column_index]
            update_next_cell(next_cell, current_cell, current_neighbours, plasmid)


plasmid = [Gene([Condition("A", Ordering.LT, 1)], [ProduceMorphogen("B", 4)])]
current_tissue = Tissue(3, 3)
current_tissue[1][1].is_alive = True
next_tissue = copy.deepcopy(current_tissue)

while True:
    step(current_tissue, next_tissue, plasmid)
    print(current_tissue)
    current_tissue, next_tissue = next_tissue, current_tissue
    if input("enter nothing for next: ") != "":
        break
