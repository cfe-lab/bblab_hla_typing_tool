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
        ]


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

    # The currently_running method returns an integer (or None) for the index
    # of the currently-running interpretation.
    currently_running = serializers.SerializerMethodField(
        method_name="currently_running"
    )
    # The is_complete method returns a boolean.
    is_complete = serializers.SerializerMethodField(method_name="is_complete")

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
