from django.contrib.sessions.models import Session
from rest_framework import serializers

from .models import DbMatchingAllelePair, Interpretation, Run, UnmatchedSequence


class DbMatchingAllelePairSerializer(serializers.HyperlinkedModelSerializer):
    class Meta:
        model = DbMatchingAllelePair
        fields = [
            "url",
            "found_at",
            "allele_1",
            "allele_2",
            "sequence",
        ]


class InterpretationSerializer(serializers.HyperlinkedModelSerializer):
    matching_allele_pairs = DbMatchingAllelePairSerializer(many=True)

    alleles_clean = serializers.SerializerMethodField()
    alleles_all = serializers.SerializerMethodField()
    ambiguous = serializers.SerializerMethodField()
    homozygous = serializers.SerializerMethodField()
    mismatch_count = serializers.SerializerMethodField()
    mismatches = serializers.SerializerMethodField()

    class Meta:
        model = Interpretation
        fields = [
            "url",
            "start_time",
            "end_time",
            "index",
            "name",
            "status",
            "exon2",
            "intron",
            "exon3",
            "locus",
            "matching_allele_pairs",
            "alleles_clean",
            "alleles_all",
            "ambiguous",
            "homozygous",
            "mismatch_count",
            "mismatches",
        ]

    def get_alleles_clean(self, obj: Interpretation) -> str:
        return obj.as_table_row.alleles_clean

    def get_alleles_all(self, obj: Interpretation) -> str:
        return obj.as_table_row.alleles

    def get_ambiguous(self, obj: Interpretation) -> bool:
        return obj.as_table_row.ambiguous

    def get_homozygous(self, obj: Interpretation) -> bool:
        return obj.as_table_row.homozygous

    def get_mismatch_count(self, obj: Interpretation) -> int:
        return obj.as_table_row.mismatch_count

    def get_mismatches(self, obj: Interpretation) -> int:
        return obj.as_table_row.mismatches


class UnmatchedSequenceSerializer(serializers.HyperlinkedModelSerializer):
    class Meta:
        model = UnmatchedSequence
        fields = [
            "url",
            "run",
            "name",
        ]


class RunSerializer(serializers.HyperlinkedModelSerializer):
    unmatched_sequences = UnmatchedSequenceSerializer(many=True)
    interpretations = InterpretationSerializer(many=True)

    currently_running = serializers.SerializerMethodField()
    is_complete = serializers.SerializerMethodField()

    class Meta:
        model = Run
        fields = [
            "url",
            "session",
            "creation_time",
            "worker_channel_name",
            "mode",
            "cancelled",
            "unmatched_sequences",
            "interpretations",
            "currently_running",
            "is_complete",
        ]

    def get_currently_running(self, obj: Run) -> int | None:
        curr_interp = obj.currently_running():
        if curr_interp is not None:
            return curr_interp.index
        return None

    def get_is_complete(self, obj: Run) -> bool:
        return obj.is_complete()
